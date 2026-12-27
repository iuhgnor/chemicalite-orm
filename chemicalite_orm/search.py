"""Substructure and similarity search helpers backed by ChemicaLite's rdtree."""

from __future__ import annotations

import functools
import json
import re
from typing import Any, Union

from sqlalchemy import LargeBinary, Select, bindparam, column, event, func, or_, select, table, text
from sqlalchemy.engine import Connection, Engine
from sqlalchemy.orm import DeclarativeBase
from rdkit import Chem
from rdkit.Chem import MACCSkeys, rdFingerprintGenerator, rdGeneralizedSubstruct
from rdkit.Chem.rdchem import MolBundle

from .types import Mol

_FINGERPRINT_TYPES = (
    "morgan",
    "feat_morgan",
    "layered",
    "atom_pairs",
    "topological_torsion",
    "maccs",
)


def _quote(identifier: str) -> str:
    return '"' + identifier.replace('"', '""') + '"'


def _query_bfp(fingerprint, bits: int) -> bytes:
    """Serialize an RDKit fingerprint in ChemicaLite's fixed BFP format."""
    payload = bytearray((bits + 7) // 8)
    for bit in fingerprint.GetOnBits():
        payload[bit // 8] |= 1 << (bit % 8)
    return b"BFP\0" + bytes(payload)


def _rdkit_query_fingerprint(mol, fp_type: str, bits: int, radius: int):
    if fp_type == "morgan":
        return rdFingerprintGenerator.GetMorganGenerator(
            radius=radius, fpSize=bits
        ).GetFingerprint(mol)
    if fp_type == "feat_morgan":
        return rdFingerprintGenerator.GetMorganGenerator(
            radius=radius,
            fpSize=bits,
            atomInvariantsGenerator=(
                rdFingerprintGenerator.GetMorganFeatureAtomInvGen()
            ),
        ).GetFingerprint(mol)
    if fp_type == "layered":
        return Chem.LayeredFingerprint(mol, fpSize=bits)
    if fp_type == "atom_pairs":
        return rdFingerprintGenerator.GetAtomPairGenerator(
            fpSize=bits
        ).GetFingerprint(mol)
    if fp_type == "topological_torsion":
        return rdFingerprintGenerator.GetTopologicalTorsionGenerator(
            fpSize=bits
        ).GetFingerprint(mol)
    if fp_type == "maccs":
        return MACCSkeys.GenMACCSKeys(mol)
    raise ValueError(
        f"fp_type must be one of {', '.join(_FINGERPRINT_TYPES)}"
    )


def _fingerprint_sql(mol_expr: str, fp_type: str, bits: int, radius: int) -> str:
    if fp_type == "morgan":
        return f"mol_morgan_bfp({mol_expr}, {radius}, {bits})"
    if fp_type == "feat_morgan":
        return f"mol_feat_morgan_bfp({mol_expr}, {radius}, {bits})"
    if fp_type == "layered":
        return f"mol_layered_bfp({mol_expr}, {bits})"
    if fp_type == "atom_pairs":
        return f"mol_atom_pairs_bfp({mol_expr}, {bits})"
    if fp_type == "topological_torsion":
        return f"mol_topological_torsion_bfp({mol_expr}, {bits})"
    if fp_type == "maccs":
        return f"mol_maccs_bfp({mol_expr})"
    raise ValueError(
        f"fp_type must be one of {', '.join(_FINGERPRINT_TYPES)}"
    )


_RDKIT_UDF_NAME = "chemicalite_rdkit_is_substruct"
_RDKIT_EXTENDED_UDF_NAME = "chemicalite_rdkit_extended_is_substruct"
_MATCH_PARAM_SCALAR_FIELDS = (
    "aromaticMatchesConjugated",
    "maxMatches",
    "maxRecursiveMatches",
    "numThreads",
    "recursionPossible",
    "specifiedStereoQueryMatchesUnspecified",
    "uniquify",
    "useChirality",
    "useEnhancedStereo",
    "useGenericMatchers",
    "useQueryQueryMatches",
)
_MATCH_PARAM_VECTOR_FIELDS = ("atomProperties", "bondProperties")


def _serialize_match_params(params: Chem.SubstructMatchParameters) -> str:
    if not isinstance(params, Chem.SubstructMatchParameters):
        raise TypeError("match_params must be a Chem.SubstructMatchParameters")
    data = {}
    for field in _MATCH_PARAM_SCALAR_FIELDS:
        data[field] = getattr(params, field)
    for field in _MATCH_PARAM_VECTOR_FIELDS:
        data[field] = list(getattr(params, field))
    return json.dumps(data, sort_keys=True)


def _match_params_from_json(params_json):
    if not params_json:
        return None
    data = json.loads(params_json)
    params = Chem.SubstructMatchParameters()
    for field in _MATCH_PARAM_SCALAR_FIELDS:
        if field in data:
            setattr(params, field, data[field])
    for field in _MATCH_PARAM_VECTOR_FIELDS:
        value = data.get(field)
        if value:
            setattr(params, field, value)
    return params


def _rdkit_is_substruct_udf(target_binary, query_binary, params_json):
    if target_binary is None or query_binary is None:
        return 0
    target = Chem.Mol(bytes(target_binary))
    query = Chem.Mol(bytes(query_binary))
    params = _match_params_from_json(params_json)
    if params is None:
        return int(target.HasSubstructMatch(query))
    return int(target.HasSubstructMatch(query, params))


@functools.lru_cache(maxsize=16)
def _load_extended_query(query_binary: bytes):
    return rdGeneralizedSubstruct.ExtendedQueryMol(bytes(query_binary))


def _rdkit_extended_is_substruct_udf(target_binary, query_binary, params_json):
    if target_binary is None or query_binary is None:
        return 0
    target = Chem.Mol(bytes(target_binary))
    extended = _load_extended_query(bytes(query_binary))
    params = _match_params_from_json(params_json)
    if params is None:
        return int(
            rdGeneralizedSubstruct.MolHasSubstructMatch(target, extended)
        )
    return int(
        rdGeneralizedSubstruct.MolHasSubstructMatch(target, extended, params)
    )


def _register_rdkit_udf(dbapi_connection) -> None:
    dbapi_connection.create_function(
        _RDKIT_UDF_NAME, 3, _rdkit_is_substruct_udf, deterministic=True
    )
    dbapi_connection.create_function(
        _RDKIT_EXTENDED_UDF_NAME,
        3,
        _rdkit_extended_is_substruct_udf,
        deterministic=True,
    )


def register_rdkit_functions(target) -> None:
    """Register RDKit SQL functions on a SQLAlchemy Engine or Connection.

    Call this before using ``has_substructure(..., match_params=...)`` or
    ``has_substructure(ExtendedQueryMol, ...)``. The registered UDFs apply
    RDKit's ``SubstructMatchParameters`` (chirality, stereo, match limits,
    query-query matching and so on) and RDKit's generalized substructure
    matcher for link nodes and position variation queries.
    """
    if isinstance(target, Engine):
        @event.listens_for(target, "connect")
        def _on_connect(dbapi_connection, connection_record):
            _register_rdkit_udf(dbapi_connection)
        return
    if isinstance(target, Connection):
        _register_rdkit_udf(target.connection.dbapi_connection)
        return
    raise TypeError("target must be a SQLAlchemy Engine or Connection")


def _metric_functions(metric: str):
    if metric == "tanimoto":
        return func.bfp_tanimoto, func.rdtree_tanimoto
    if metric == "dice":
        return func.bfp_dice, None
    raise ValueError("metric must be 'tanimoto' or 'dice'")


def _prepare_concrete_query(query: Union[str, Chem.Mol], arg_name: str) -> Chem.Mol:
    if isinstance(query, str):
        if not query:
            raise TypeError(
                f"{arg_name} must be a non-empty SMILES string or an RDKit Mol"
            )
        query_mol = Chem.MolFromSmiles(query)
        if query_mol is None:
            raise ValueError(f"invalid SMILES: {query!r}")
    elif isinstance(query, Chem.Mol):
        query_mol = query
    else:
        raise TypeError(
            f"{arg_name} must be a non-empty SMILES string or an RDKit Mol"
        )
    if query_mol.GetNumAtoms() == 0:
        raise ValueError("query molecule must contain at least one atom")
    if query_mol.HasQuery():
        raise ValueError(
            "query must be a concrete molecule, not a SMARTS/query molecule"
        )
    return query_mol


def _bound_mol_expr(query_mol: Chem.Mol, name: str):
    return func.mol_from_binary_mol(
        bindparam(
            name,
            value=query_mol.ToBinary(),
            type_=LargeBinary,
            unique=True,
        )
    )


def _prepare_substructure_query(
    query: Union[str, Chem.Mol],
    adjust: Union[bool, Chem.AdjustQueryParameters, None],
) -> Chem.Mol:
    """Parse a SMILES string or copy an RDKit query and apply query tuning."""
    if isinstance(query, str):
        if not query:
            raise TypeError(
                "submol_smiles must be a non-empty SMILES string or an RDKit Mol"
            )
        query_mol = Chem.MolFromSmiles(query)
        if query_mol is None:
            raise ValueError(f"invalid SMILES: {query!r}")
    elif isinstance(query, Chem.Mol):
        query_mol = query
    else:
        raise TypeError(
            "submol_smiles must be a non-empty SMILES string or an RDKit Mol"
        )

    if adjust is None or adjust is False:
        return query_mol
    if adjust is True:
        parameters = Chem.AdjustQueryParameters()
    elif isinstance(adjust, Chem.AdjustQueryParameters):
        parameters = adjust
    else:
        raise TypeError("adjust must be a bool or Chem.AdjustQueryParameters")

    # Do not alter a caller-owned RDKit molecule. The adjusted copy is also
    # what is serialized and sent to SQLite.
    adjusted = Chem.AdjustQueryProperties(Chem.Mol(query_mol), parameters)
    if adjusted is None:
        raise ValueError("could not adjust the substructure query")
    return adjusted


class _ChemSelect(Select):
    """A model SELECT that remembers how to order similarity matches."""

    inherit_cache = True

    def order_by_similarity(self):
        score = getattr(self, "_chem_score", None)
        if score is None:
            raise AttributeError(
                "order_by_similarity() is only available for similar_to()"
            )
        if getattr(self, "_chem_similarity_ordered", False):
            return self
        stmt = self.order_by(score().desc(), self._chem_id.asc())
        stmt._chem_similarity_ordered = True
        return stmt

    def with_similarity_score(self, label: str = "similarity"):
        score = getattr(self, "_chem_score", None)
        if score is None:
            raise AttributeError(
                "with_similarity_score() is only available for similar_to()"
            )
        if not isinstance(label, str) or not label:
            raise ValueError("label must be a non-empty string")
        stmt = self.add_columns(score().label(label))
        stmt._chem_score = score
        stmt._chem_id = self._chem_id
        if getattr(self, "_chem_similarity_ordered", False):
            stmt._chem_similarity_ordered = True
        return stmt

    def filter_by(self, **kwargs):
        model = getattr(self, "_chem_model", None)
        if model is None:
            raise AttributeError(
                "filter_by() is only available for model queries"
            )
        return self.where(
            *(getattr(model, key) == value for key, value in kwargs.items())
        )

    def with_entities(self, *entities):
        return self.with_only_columns(*entities)

    def count(self):
        """Return a SELECT that counts the rows of this query."""
        subquery = self.order_by(None).subquery()
        return select(func.count()).select_from(subquery)


class _ChemCondition:
    """A chemical predicate that can also start an ORM query.

    SQLAlchemy uses ``__clause_element__`` when the object is placed in a
    ``WHERE`` clause. Query methods build a ``SELECT`` for the decorated model
    and mirror common ``Select`` chaining (where, join, group_by, having,
    distinct, limit, offset, filter_by, with_only_columns, count, ...); use
    :meth:`select` to reach any SQLAlchemy option not exposed here.
    """

    __slots__ = ("_condition", "_select")

    def __init__(self, condition, select_builder):
        self._condition = condition
        self._select = select_builder

    def __clause_element__(self):
        return self._condition

    def select(self):
        """Return the model query for this condition, without a row limit."""
        return self._select()

    def where(self, *criteria):
        return self._select().where(*criteria)

    def order_by(self, *criteria):
        return self._select().order_by(*criteria)

    def join(self, target, onclause=None, **kwargs):
        return self._select().join(target, onclause, **kwargs)

    def outerjoin(self, target, onclause=None, **kwargs):
        return self._select().outerjoin(target, onclause, **kwargs)

    def group_by(self, *criteria):
        return self._select().group_by(*criteria)

    def having(self, *criteria):
        return self._select().having(*criteria)

    def distinct(self, *expr):
        return self._select().distinct(*expr)

    def filter_by(self, **kwargs):
        return self._select().filter_by(**kwargs)

    def with_only_columns(self, *entities):
        return self._select().with_only_columns(*entities)

    def with_entities(self, *entities):
        return self._select().with_only_columns(*entities)

    def limit(self, limit):
        return self._select().limit(limit)

    def offset(self, offset):
        return self._select().offset(offset)

    def options(self, *options):
        return self._select().options(*options)

    def order_by_similarity(self):
        """Order similarity matches by descending exact score, then id."""
        return self._select().order_by_similarity()

    def with_similarity_score(self, label: str = "similarity"):
        """Select model rows together with their similarity score."""
        return self._select().with_similarity_score(label)

    def count(self):
        """Return a SELECT that counts the rows of this query."""
        return self._select().count()


def enable_chem_search(
    mol_col: str = "molecule",
    id_col: str = "id",
    fp_bits: int = 2048,
    fp_radius: int = 2,
    fp_type: str = "morgan",
    metric: str = "tanimoto",
):
    """Decorate a SQLAlchemy declarative model with chemical search helpers.

    The decorated class gets four search methods: ``has_substructure``,
    ``has_superstructure``, ``exact_match`` and ``similar_to``. Their results
    remain valid SQL expressions for ``WHERE`` clauses and can also start a
    model ``SELECT`` directly. Two
    ``rdtree`` virtual tables are created alongside the model's table and kept
    in sync by triggers on insert/update/delete. All column and table names
    are quoted, so reserved or unusual identifiers are safe to use.

    ``fp_type`` selects the fingerprint stored in the similarity index
    (morgan, feat_morgan, layered, atom_pairs, topological_torsion or maccs),
    and ``metric`` selects the similarity metric (tanimoto or dice).
    """
    if not isinstance(mol_col, str) or not mol_col:
        raise ValueError("mol_col must be a non-empty string")
    if not isinstance(id_col, str) or not id_col:
        raise ValueError("id_col must be a non-empty string")
    if int(fp_bits) <= 0:
        raise ValueError("fp_bits must be positive")
    if int(fp_bits) % 8:
        raise ValueError("fp_bits must be a multiple of 8")
    if int(fp_radius) < 0:
        raise ValueError("fp_radius must be non-negative")
    if fp_type not in _FINGERPRINT_TYPES:
        raise ValueError(
            f"fp_type must be one of {', '.join(_FINGERPRINT_TYPES)}"
        )
    if fp_type == "maccs" and int(fp_bits) != 168:
        raise ValueError("fp_type='maccs' requires fp_bits=168")
    if metric not in ("tanimoto", "dice"):
        raise ValueError("metric must be 'tanimoto' or 'dice'")

    def decorator(cls: type[DeclarativeBase]):
        table_name = cls.__tablename__  # type: ignore[attr-defined]
        str_idx_table = f"str_idx_{table_name}"
        sim_idx_table = f"sim_idx_{table_name}"
        bits = int(fp_bits)
        radius = int(fp_radius)
        if mol_col not in cls.__table__.c:
            raise ValueError(f"{cls.__name__} has no molecule column {mol_col!r}")
        if id_col not in cls.__table__.c:
            raise ValueError(f"{cls.__name__} has no id column {id_col!r}")
        id_column = cls.__table__.c[id_col]
        mol_column = cls.__table__.c[mol_col]
        if not isinstance(mol_column.type, Mol):
            raise ValueError(
                f"{cls.__name__} molecule column {mol_col!r} must use the Mol type"
            )
        try:
            integer_id = id_column.type.python_type is int
        except NotImplementedError:
            integer_id = False
        if not integer_id:
            raise ValueError("id_col must use an integer type")
        if not id_column.primary_key or len(cls.__table__.primary_key.columns) != 1:
            raise ValueError("id_col must be the model's single-column primary key")
        # Describe the rdtree tables to SQLAlchemy so a search can be a
        # composable ORM query instead of an opaque SQL string.
        str_index = table(str_idx_table, column("id"), column("fp"))
        sim_index = table(sim_idx_table, column("id"), column("fp"))

        def has_substructure(
            cls_,
            submol_smiles: Union[
                str,
                Chem.Mol,
                MolBundle,
                rdGeneralizedSubstruct.ExtendedQueryMol,
            ],
            *,
            adjust: Union[bool, Chem.AdjustQueryParameters, None] = None,
            match_params: Union[Chem.SubstructMatchParameters, None] = None,
        ) -> _ChemCondition:
            """Rows whose molecule contains the query as a substructure.

            The rdtree fingerprint index pre-filters candidates; the join back
            to the source table makes the result exact because pattern
            fingerprints alone can produce false positives.

            ``submol_smiles`` may be a SMILES string or an RDKit molecule
            (including one built from SMARTS). A ``MolBundle`` (for example
            from ``MarkushStructure.to_mol_bundle()``) is combined as an OR of
            its member queries. An ``ExtendedQueryMol`` (for example from
            ``MarkushStructure.to_extended_query()``) uses RDKit generalized
            matching and requires :func:`register_rdkit_functions` on the
            engine or connection. Pass ``adjust=True`` to apply
            RDKit's default :class:`~rdkit.Chem.AdjustQueryParameters`, or
            pass a configured parameters object to tune generic atoms/bonds,
            degree constraints, and ring constraints. The default,
            ``adjust=None``, preserves the query without adjustment.

            Pass ``match_params=Chem.SubstructMatchParameters(...)`` to apply
            RDKit's full post-match parameters such as ``useChirality=True``.
            This requires calling :func:`register_rdkit_functions` on the
            SQLAlchemy engine or connection first.

            The returned condition supports ``where``, ``order_by`` and
            ``limit`` directly, or :meth:`select` for the whole query.
            """
            if isinstance(submol_smiles, MolBundle):
                members = list(submol_smiles)
                if not members:
                    raise ValueError("MolBundle query contains no molecules")
                conditions = [
                    has_substructure(
                        cls_,
                        member,
                        adjust=adjust,
                        match_params=match_params,
                    )
                    for member in members
                ]
                condition = or_(
                    *[item._condition for item in conditions]
                )

                def build_bundle_select():
                    stmt = _ChemSelect(cls).where(condition)
                    stmt._chem_model = cls
                    return stmt

                return _ChemCondition(condition, build_bundle_select)

            if isinstance(
                submol_smiles, rdGeneralizedSubstruct.ExtendedQueryMol
            ):
                if adjust is not None:
                    raise ValueError(
                        "adjust is not supported for ExtendedQueryMol queries"
                    )
                match_params_json = (
                    None
                    if match_params is None
                    else _serialize_match_params(match_params)
                )
                query_param = bindparam(
                    "_chem_extended_query",
                    value=submol_smiles.ToBinary(),
                    type_=LargeBinary,
                    unique=True,
                )
                params_param = bindparam(
                    "_chem_extended_params",
                    value=match_params_json,
                    unique=True,
                )

                def extended_ids():
                    src = cls.__table__.alias("_chem_src")
                    return select(src.c[id_col]).where(
                        func.chemicalite_rdkit_extended_is_substruct(
                            func.mol_to_binary_mol(src.c[mol_col]),
                            query_param,
                            params_param,
                        )
                        == 1
                    )

                condition = id_column.in_(extended_ids())

                def build_extended_select():
                    stmt = _ChemSelect(cls).where(condition)
                    stmt._chem_model = cls
                    return stmt

                return _ChemCondition(condition, build_extended_select)

            query_mol = _prepare_substructure_query(submol_smiles, adjust)
            match_params_json = (
                None
                if match_params is None
                else _serialize_match_params(match_params)
            )
            query_pattern_bfp = _query_bfp(
                Chem.PatternFingerprint(query_mol, fpSize=bits), bits
            )
            query_expr = _bound_mol_expr(query_mol, "_chem_substructure_query")

            def candidate_ids():
                src = cls.__table__.alias("_chem_src")
                criteria = [
                    str_index.c.fp.op("MATCH")(
                        func.rdtree_subset(
                            bindparam(
                                "_chem_pattern_bfp",
                                value=query_pattern_bfp,
                                type_=LargeBinary,
                                unique=True,
                            )
                        )
                    )
                ]
                if match_params_json is None:
                    criteria.append(
                        func.mol_is_substruct(src.c[mol_col], query_expr)
                    )
                else:
                    criteria.append(
                        func.chemicalite_rdkit_is_substruct(
                            func.mol_to_binary_mol(src.c[mol_col]),
                            bindparam(
                                "_chem_match_query",
                                value=query_mol.ToBinary(),
                                type_=LargeBinary,
                                unique=True,
                            ),
                            bindparam(
                                "_chem_match_params",
                                value=match_params_json,
                                unique=True,
                            ),
                        )
                        == 1
                    )
                return (
                    select(str_index.c.id)
                    .select_from(str_index)
                    .join(src, src.c[id_col] == str_index.c.id)
                    .where(*criteria)
                )

            # IN keeps the existing form composable with any outer SELECT.
            # The source table is aliased because the outer query also uses
            # the model's table; an unaliased join would be correlated away.
            # Reusing the condition for convenience queries keeps the
            # substructure SQL identical to the established WHERE form.
            condition = id_column.in_(candidate_ids())

            def build_select():
                stmt = _ChemSelect(cls).where(condition)
                stmt._chem_model = cls
                return stmt

            return _ChemCondition(condition, build_select)

        def similar_to(
            cls_,
            query_smiles: Union[str, Chem.Mol],
            threshold: float = 0.7,
        ) -> _ChemCondition:
            """Rows with configured fingerprint similarity >= ``threshold``.

            ``query_smiles`` may be a SMILES string or an RDKit molecule.
            The model's ``fp_type`` and ``metric`` determine the fingerprint
            and scoring function. Tanimoto uses ``rdtree_tanimoto`` to
            pre-filter candidates; Dice scans the stored fingerprints. The
            exact score is always verified on the candidate set. To rank
            results, use ``order_by_similarity()``; use
            ``with_similarity_score()`` to select the score alongside each
            model row.
            """
            query_mol_obj = _prepare_concrete_query(query_smiles, "query_smiles")
            if isinstance(threshold, bool) or not isinstance(threshold, (int, float)):
                raise TypeError("threshold must be a number")
            if not 0.0 <= float(threshold) <= 1.0:
                raise ValueError("threshold must be between 0 and 1")
            value = float(threshold)
            query_bfp = _query_bfp(
                _rdkit_query_fingerprint(query_mol_obj, fp_type, bits, radius),
                bits,
            )
            score_fn, prefilter_fn = _metric_functions(metric)

            def query_fp():
                return bindparam(
                    "_chem_query_fp", value=query_bfp, type_=LargeBinary, unique=True
                )

            def matches():
                exact = score_fn(sim_index.c.fp, query_fp()) >= value
                if prefilter_fn is None or value == 0.0:
                    # rdtree_tanimoto omits candidates with zero shared bits.
                    # At threshold zero those still satisfy Tanimoto >= 0.
                    # Dice has no rdtree MATCH access method, so it scans the
                    # stored fingerprints.
                    return (exact,)
                return (
                    sim_index.c.fp.op("MATCH")(
                        prefilter_fn(query_fp(), value)
                    ),
                    exact,
                )

            def candidate_ids():
                return select(sim_index.c.id).where(*matches())

            def score():
                return score_fn(sim_index.c.fp, query_fp())

            def build_select():
                stmt = (
                    _ChemSelect(cls)
                    .join(
                        sim_index,
                        id_column == sim_index.c.id,
                    )
                    .where(*matches())
                )
                stmt._chem_score = score
                stmt._chem_id = id_column
                stmt._chem_model = cls
                return stmt

            return _ChemCondition(id_column.in_(candidate_ids()), build_select)

        def has_superstructure(
            cls_,
            query_smiles: Union[str, Chem.Mol],
        ) -> _ChemCondition:
            """Rows whose molecule is a substructure of the query molecule.

            This is the reverse direction of ``has_substructure()``: pass a
            larger query molecule to find stored molecules contained within it.
            The comparison uses ``mol_is_superstruct`` on every row because
            ChemicaLite does not provide an rdtree access method for this
            direction.
            """
            query_mol = _prepare_concrete_query(
                query_smiles, "superstructure_query"
            )
            query_expr = _bound_mol_expr(
                query_mol, "_chem_superstructure_query"
            )

            def candidate_ids():
                src = cls.__table__.alias("_chem_src")
                return select(src.c[id_col]).where(
                    func.mol_is_superstruct(src.c[mol_col], query_expr)
                )

            condition = id_column.in_(candidate_ids())

            def build_select():
                stmt = _ChemSelect(cls).where(condition)
                stmt._chem_model = cls
                return stmt

            return _ChemCondition(condition, build_select)

        def exact_match(
            cls_,
            query_smiles: Union[str, Chem.Mol],
        ) -> _ChemCondition:
            """Rows whose molecule is canonically equal to the query molecule."""
            query_mol = _prepare_concrete_query(query_smiles, "exact_query")
            query_expr = _bound_mol_expr(query_mol, "_chem_exact_query")

            def candidate_ids():
                src = cls.__table__.alias("_chem_src")
                return select(src.c[id_col]).where(
                    func.mol_cmp(src.c[mol_col], query_expr) == 0
                )

            condition = id_column.in_(candidate_ids())

            def build_select():
                stmt = _ChemSelect(cls).where(condition)
                stmt._chem_model = cls
                return stmt

            return _ChemCondition(condition, build_select)

        cls.has_substructure = classmethod(has_substructure)  # type: ignore[attr-defined]
        cls.has_superstructure = classmethod(has_superstructure)  # type: ignore[attr-defined]
        cls.exact_match = classmethod(exact_match)  # type: ignore[attr-defined]
        cls.similar_to = classmethod(similar_to)  # type: ignore[attr-defined]
        cls._chem_search_config = {  # type: ignore[attr-defined]
            "table_name": table_name,
            "mol_col": mol_col,
            "id_col": id_col,
            "fp_bits": bits,
            "fp_radius": radius,
            "fp_type": fp_type,
            "metric": metric,
        }

        @event.listens_for(cls.__table__, "after_create")
        def _create_index_tables(target, connection, **kw):
            # A table dropped outside SQLAlchemy's metadata leaves its rdtree
            # tables behind; the newly created table starts empty, so any
            # existing index rows are stale. Remove them before recreating.
            for index_table in (str_idx_table, sim_idx_table):
                connection.execute(
                    text(f"DROP TABLE IF EXISTS {_quote(index_table)}")
                )
            create_index_tables(
                connection,
                table_name=table_name,
                mol_col=mol_col,
                id_col=id_col,
                bits=bits,
                radius=radius,
                fp_type=fp_type,
            )

        @event.listens_for(cls.__table__, "after_drop")
        def _drop_index_tables(target, connection, **kw):
            # The virtual tables are not part of the model's metadata, so
            # drop them explicitly; otherwise a later create_all would reuse
            # stale fingerprints for an empty table.
            for index_table in (str_idx_table, sim_idx_table):
                connection.execute(
                    text(f"DROP TABLE IF EXISTS {_quote(index_table)}")
                )

        def rebuild_index(connection) -> None:
            """Rebuild the two rdtree index tables from the model's data.

            Call this after loading rows outside the ORM (or when the index
            tables were dropped/out of sync). Pass the SQLAlchemy
            ``Connection``; ``None`` cells are skipped because they cannot be
            fingerprinted.
            """
            rebuild_index_tables(
                connection,
                table_name=table_name,
                mol_col=mol_col,
                id_col=id_col,
                bits=bits,
                radius=radius,
                fp_type=fp_type,
            )

        cls.rebuild_index = rebuild_index  # type: ignore[attr-defined]

        def bulk_insert(cls_, connection, rows) -> int:
            """Insert row mappings in bulk and rebuild the indexes once.

            ``rows`` is an iterable of dictionaries accepted by
            ``cls.__table__.insert()``; molecule values may be SMILES strings
            or RDKit ``Mol`` objects. Triggers are dropped during the insert,
            then both index tables are rebuilt and triggers recreated. The
            operation runs inside a transaction or savepoint, so a failed load
            leaves previous rows and indexes intact.
            """
            records = list(rows)
            if not records:
                return 0
            transaction = (
                connection.begin_nested()
                if connection.in_transaction()
                else connection.begin()
            )
            with transaction:
                _drop_triggers(connection, table_name)
                connection.execute(cls.__table__.insert(), records)
                rebuild_index_tables(
                    connection,
                    table_name=table_name,
                    mol_col=mol_col,
                    id_col=id_col,
                    bits=bits,
                    radius=radius,
                    fp_type=fp_type,
                )
            return len(records)

        cls.bulk_insert = classmethod(bulk_insert)  # type: ignore[attr-defined]

        def validate_index(cls_, connection) -> list[str]:
            """Return mismatches between the model config and live indexes."""
            return validate_index_tables(
                connection,
                table_name=table_name,
                mol_col=mol_col,
                id_col=id_col,
                bits=bits,
                radius=radius,
                fp_type=fp_type,
            )

        def ensure_index(cls_, connection) -> bool:
            """Rebuild the indexes if they are missing or out of date.

            Returns ``True`` when a rebuild was performed and ``False``
            when the existing tables and triggers already match the model
            configuration.
            """
            issues = validate_index_tables(
                connection,
                table_name=table_name,
                mol_col=mol_col,
                id_col=id_col,
                bits=bits,
                radius=radius,
                fp_type=fp_type,
            )
            if not issues:
                return False
            if _master_sql(connection, "table", table_name) is None:
                raise ValueError(f"source table {table_name!r} does not exist")
            rebuild_index_tables(
                connection,
                table_name=table_name,
                mol_col=mol_col,
                id_col=id_col,
                bits=bits,
                radius=radius,
                fp_type=fp_type,
            )
            return True

        cls.validate_index = classmethod(validate_index)  # type: ignore[attr-defined]
        cls.ensure_index = classmethod(ensure_index)  # type: ignore[attr-defined]
        return cls

    return decorator


def _index_names(table_name: str) -> tuple[str, str]:
    return f"str_idx_{table_name}", f"sim_idx_{table_name}"


def _drop_triggers(connection: Any, table_name: str) -> None:
    for prefix in ("trg_insert_", "trg_delete_", "trg_update_"):
        connection.execute(
            text(f"DROP TRIGGER IF EXISTS {_quote(prefix + table_name)}")
        )


def _master_sql(connection: Any, kind: str, name: str):
    return connection.execute(
        text("SELECT sql FROM sqlite_master WHERE type = :kind AND name = :name"),
        {"kind": kind, "name": name},
    ).scalars().first()


def _normalize_sql(sql: str) -> str:
    return " ".join(sql.split())


def validate_index_tables(
    connection: Any,
    *,
    table_name: str,
    mol_col: str,
    id_col: str,
    bits: int,
    radius: int,
    fp_type: str = "morgan",
) -> list[str]:
    """Return problems found in the index tables and triggers for a model."""
    if fp_type not in _FINGERPRINT_TYPES:
        raise ValueError(
            f"fp_type must be one of {', '.join(_FINGERPRINT_TYPES)}"
        )
    if _master_sql(connection, "table", table_name) is None:
        return [f"source table {table_name!r} does not exist"]

    str_table, sim_table = _index_names(table_name)
    issues = []
    for label, name in (
        ("substructure index", str_table),
        ("similarity index", sim_table),
    ):
        sql = _master_sql(connection, "table", name)
        if sql is None:
            issues.append(f"{label} table {name!r} does not exist")
            continue
        match = re.search(r"bits\s*\(\s*(\d+)\s*\)", sql, re.IGNORECASE)
        if match is None:
            issues.append(
                f"{label} table {name!r} has no readable bits(...) configuration"
            )
        elif int(match.group(1)) != bits:
            issues.append(
                f"{label} table {name!r} uses bits({match.group(1)}), "
                f"expected bits({bits})"
            )

    mol_q = _quote(mol_col)
    id_q = _quote(id_col)
    str_q = _quote(str_table)
    sim_q = _quote(sim_table)
    pattern_call = f"mol_pattern_bfp(NEW.{mol_q}, {bits})"
    sim_call = _fingerprint_sql(f"NEW.{mol_q}", fp_type, bits, radius)
    delete_expected = [
        f"DELETE FROM {str_q} WHERE id = OLD.{id_q}",
        f"DELETE FROM {sim_q} WHERE id = OLD.{id_q}",
    ]
    insert_expected = [
        f"SELECT NEW.{id_q}, {pattern_call}",
        f"SELECT NEW.{id_q}, {sim_call}",
    ]
    config_description = (
        f"mol_col={mol_col!r}, id_col={id_col!r}, fp_type={fp_type!r}, "
        f"fp_bits={bits}, fp_radius={radius}"
    )
    for prefix, label in (
        ("trg_insert_", "insert"),
        ("trg_delete_", "delete"),
        ("trg_update_", "update"),
    ):
        name = prefix + table_name
        sql = _master_sql(connection, "trigger", name)
        if sql is None:
            issues.append(f"{label} trigger {name!r} does not exist")
            continue
        normalized = _normalize_sql(sql)
        expected = delete_expected if label == "delete" else insert_expected
        if not all(
            _normalize_sql(item) in normalized for item in expected
        ):
            issues.append(
                f"{label} trigger {name!r} does not match configured index "
                f"({config_description})"
            )
    return issues


def create_index_tables(
    connection: Any,
    *,
    table_name: str,
    mol_col: str,
    id_col: str,
    bits: int,
    radius: int,
    fp_type: str = "morgan",
) -> None:
    """Create rdtree index tables and triggers for ``table_name``."""
    if fp_type not in _FINGERPRINT_TYPES:
        raise ValueError(
            f"fp_type must be one of {', '.join(_FINGERPRINT_TYPES)}"
        )
    str_table, sim_table = _index_names(table_name)
    table_q = _quote(table_name)
    str_q = _quote(str_table)
    sim_q = _quote(sim_table)
    mol_q = _quote(mol_col)
    id_q = _quote(id_col)
    sim_expr = _fingerprint_sql(f"NEW.{mol_q}", fp_type, bits, radius)

    # Rebuilds can change fp_bits/fp_radius. Remove the old triggers so the
    # new definitions cannot be skipped by CREATE TRIGGER IF NOT EXISTS.
    _drop_triggers(connection, table_name)
    connection.execute(
        text(
            f"CREATE VIRTUAL TABLE IF NOT EXISTS {str_q} "
            f"USING rdtree(id integer, fp bits({bits}))"
        )
    )
    connection.execute(
        text(
            f"CREATE VIRTUAL TABLE IF NOT EXISTS {sim_q} "
            f"USING rdtree(id integer, fp bits({bits}))"
        )
    )

    connection.execute(
        text(f"""
            CREATE TRIGGER IF NOT EXISTS {_quote(f"trg_insert_{table_name}")}
            AFTER INSERT ON {table_q}
            BEGIN
                INSERT INTO {str_q}(id, fp)
                SELECT NEW.{id_q}, mol_pattern_bfp(NEW.{mol_q}, {bits})
                WHERE NEW.{mol_q} IS NOT NULL;

                INSERT INTO {sim_q}(id, fp)
                SELECT NEW.{id_q}, {sim_expr}
                WHERE NEW.{mol_q} IS NOT NULL;
            END;
        """)
    )
    connection.execute(
        text(f"""
            CREATE TRIGGER IF NOT EXISTS {_quote(f"trg_delete_{table_name}")}
            AFTER DELETE ON {table_q}
            BEGIN
                DELETE FROM {str_q} WHERE id = OLD.{id_q};
                DELETE FROM {sim_q} WHERE id = OLD.{id_q};
            END;
        """)
    )
    # Trigger on updates to the molecule OR the primary key: a primary-key
    # update would otherwise leave the old index row behind.
    connection.execute(
        text(f"""
            CREATE TRIGGER IF NOT EXISTS {_quote(f"trg_update_{table_name}")}
            AFTER UPDATE OF {mol_q}, {id_q} ON {table_q}
            BEGIN
                DELETE FROM {str_q} WHERE id = OLD.{id_q};
                DELETE FROM {sim_q} WHERE id = OLD.{id_q};

                INSERT INTO {str_q}(id, fp)
                SELECT NEW.{id_q}, mol_pattern_bfp(NEW.{mol_q}, {bits})
                WHERE NEW.{mol_q} IS NOT NULL;

                INSERT INTO {sim_q}(id, fp)
                SELECT NEW.{id_q}, {sim_expr}
                WHERE NEW.{mol_q} IS NOT NULL;
            END;
        """)
    )


def rebuild_index_tables(
    connection: Any,
    *,
    table_name: str,
    mol_col: str,
    id_col: str,
    bits: int,
    radius: int,
    fp_type: str = "morgan",
) -> None:
    """Drop and repopulate the rdtree index tables from ``table_name``.

    ``rdtree`` does not accept ``INSERT ... SELECT`` (the engine reports
    ``constraint failed``), so rows are inserted one at a time through
    executemany.
    """
    if fp_type not in _FINGERPRINT_TYPES:
        raise ValueError(
            f"fp_type must be one of {', '.join(_FINGERPRINT_TYPES)}"
        )
    str_table, sim_table = _index_names(table_name)
    table_q = _quote(table_name)
    str_q = _quote(str_table)
    sim_q = _quote(sim_table)
    mol_q = _quote(mol_col)
    id_q = _quote(id_col)

    transaction = (
        connection.begin_nested() if connection.in_transaction() else connection.begin()
    )
    with transaction:
        connection.execute(text(f"DROP TABLE IF EXISTS {str_q}"))
        connection.execute(text(f"DROP TABLE IF EXISTS {sim_q}"))
        create_index_tables(
            connection,
            table_name=table_name,
            mol_col=mol_col,
            id_col=id_col,
            bits=bits,
            radius=radius,
            fp_type=fp_type,
        )

        rows = connection.execute(
            text(f"SELECT {id_q}, {mol_q} FROM {table_q} ORDER BY {id_q}")
        ).fetchall()
        str_rows = []
        sim_rows = []
        for rowid, mol_value in rows:
            if mol_value is None:
                continue
            params = {"rowid": rowid, "mol": mol_value}
            str_rows.append(params)
            sim_rows.append(params)
        if str_rows:
            connection.execute(
                text(
                    f"INSERT INTO {str_q}(id, fp) "
                    f"VALUES (:rowid, mol_pattern_bfp(:mol, {bits}))"
                ),
                str_rows,
            )
            connection.execute(
                text(
                    f"INSERT INTO {sim_q}(id, fp) "
                    f"VALUES (:rowid, {_fingerprint_sql(':mol', fp_type, bits, radius)})"
                ),
                sim_rows,
            )
