"""SQLAlchemy expression wrappers for ChemicaLite SQL functions.

Function names follow the names registered by the ``chemicalite`` SQLite
extension (2024.05.1). ``mol_prop_list`` and ``mol_replace_substructs`` are
virtual-table modules in the extension rather than scalar functions, so they
are exposed as table-valued helpers below instead of scalar GenericFunctions.

RDKit ``Mol`` and fingerprint objects passed as arguments are coerced to the
corresponding ``Mol``/``Bfp`` column types before binding.
"""

from rdkit import Chem
from sqlalchemy import column, type_coerce
from sqlalchemy.dialects.sqlite import BLOB
from sqlalchemy.sql import functions
from sqlalchemy.types import TEXT, Float, Integer

from .types import Bfp, Mol

# (SQL function name, return type, optional docstring)
_FUNCTIONS = [
    # Molecule constructors / conversions
    ("mol_from_smiles", Mol, None),
    ("mol_from_smarts", Mol, None),
    ("mol_from_molblock", Mol, None),
    ("mol_from_binary_mol", Mol, None),
    ("mol_to_smiles", TEXT, None),
    ("mol_to_smarts", TEXT, None),
    ("mol_to_molblock", TEXT, None),
    ("mol_to_binary_mol", BLOB, None),
    # Comparisons and descriptors
    ("mol_is_substruct", Integer, None),
    ("mol_is_superstruct", Integer, None),
    ("mol_cmp", Integer, None),
    ("mol_hba", Integer, None),
    ("mol_hbd", Integer, None),
    ("mol_num_atms", Integer, None),
    ("mol_num_hvyatms", Integer, None),
    ("mol_num_rotatable_bonds", Integer, None),
    ("mol_num_hetatms", Integer, None),
    ("mol_num_rings", Integer, None),
    ("mol_num_aromatic_rings", Integer, None),
    ("mol_num_aliphatic_rings", Integer, None),
    ("mol_num_saturated_rings", Integer, None),
    ("mol_amw", Float, None),
    ("mol_tpsa", Float, None),
    ("mol_fraction_csp3", Float, None),
    ("mol_chi0v", Float, None),
    ("mol_chi1v", Float, None),
    ("mol_chi2v", Float, None),
    ("mol_chi3v", Float, None),
    ("mol_chi4v", Float, None),
    ("mol_chi0n", Float, None),
    ("mol_chi1n", Float, None),
    ("mol_chi2n", Float, None),
    ("mol_chi3n", Float, None),
    ("mol_chi4n", Float, None),
    ("mol_kappa1", Float, None),
    ("mol_kappa2", Float, None),
    ("mol_kappa3", Float, None),
    ("mol_logp", Float, None),
    ("mol_formula", TEXT, None),
    # Structure hashes
    ("mol_hash_anonymousgraph", TEXT, None),
    ("mol_hash_elementgraph", TEXT, None),
    ("mol_hash_canonicalsmiles", TEXT, None),
    ("mol_hash_murckoscaffold", TEXT, None),
    ("mol_hash_extendedmurcko", TEXT, None),
    ("mol_hash_molformula", TEXT, None),
    ("mol_hash_atombondcounts", TEXT, None),
    ("mol_hash_degreevector", TEXT, None),
    ("mol_hash_mesomer", TEXT, None),
    ("mol_hash_hetatomtautomer", TEXT, None),
    ("mol_hash_hetatomprotomer", TEXT, None),
    ("mol_hash_redoxpair", TEXT, None),
    ("mol_hash_regioisomer", TEXT, None),
    ("mol_hash_netcharge", TEXT, None),
    ("mol_hash_smallworldindexbr", TEXT, None),
    ("mol_hash_smallworldindexbrl", TEXT, None),
    ("mol_hash_arthorsubstructureorder", TEXT, None),
    # Properties (scalar accessors)
    ("mol_has_prop", Integer, None),
    ("mol_set_prop", Mol, None),
    ("mol_get_text_prop", TEXT, None),
    ("mol_get_int_prop", Integer, None),
    ("mol_get_float_prop", Float, None),
    # Structure edits / standardisation
    ("mol_delete_substructs", Mol, None),
    ("mol_replace_sidechains", Mol, None),
    ("mol_replace_core", Mol, None),
    ("mol_murcko_decompose", Mol, None),
    ("mol_find_mcs", Mol, None),
    ("mol_cleanup", Mol, None),
    ("mol_normalize", Mol, None),
    ("mol_reionize", Mol, None),
    ("mol_remove_fragments", Mol, None),
    ("mol_canonical_tautomer", Mol, None),
    ("mol_tautomer_parent", Mol, None),
    ("mol_fragment_parent", Mol, None),
    ("mol_stereo_parent", Mol, None),
    ("mol_isotope_parent", Mol, None),
    ("mol_charge_parent", Mol, None),
    ("mol_super_parent", Mol, None),
    # Fingerprints
    ("mol_layered_bfp", Bfp, None),
    ("mol_rdkit_bfp", Bfp, None),
    ("mol_atom_pairs_bfp", Bfp, None),
    ("mol_topological_torsion_bfp", Bfp, None),
    ("mol_pattern_bfp", Bfp, None),
    ("mol_morgan_bfp", Bfp, None),
    ("mol_feat_morgan_bfp", Bfp, None),
    ("mol_maccs_bfp", Bfp, None),
    # Fingerprint descriptors and similarity
    ("bfp_tanimoto", Float, None),
    ("bfp_dice", Float, None),
    ("bfp_length", Integer, None),
    ("bfp_weight", Integer, None),
    # Extension metadata
    ("chemicalite_version", TEXT, None),
    ("rdkit_version", TEXT, None),
    ("rdkit_build", TEXT, None),
    ("boost_version", TEXT, None),
    # rdtree match objects
    ("rdtree_subset", BLOB, None),
    ("rdtree_tanimoto", BLOB, None),
    # File writers
    ("sdf_writer", Integer, None),
    ("smi_writer", Integer, None),
]


def _coerce_argument(value):
    if isinstance(value, Chem.Mol):
        return type_coerce(value, Mol)
    if hasattr(value, "GetNumBits") and hasattr(value, "GetOnBits"):
        return type_coerce(value, Bfp)
    return value


def _make_function(name, return_type, doc):
    attributes = {"name": name, "inherit_cache": True}

    def __init__(self, *clauses, **kwargs):
        functions.GenericFunction.__init__(
            self, *(_coerce_argument(clause) for clause in clauses), **kwargs
        )

    attributes["__init__"] = __init__
    docs = [doc]
    if doc is None:
        docs = [f"Wrapper for the ChemicaLite SQL function ``{name}``."]
    if return_type is not None:
        attributes["type"] = return_type
        type_str = f"{return_type.__module__}.{return_type.__name__}"
        docs.append(f"Return type: :class:`{type_str}`.")
    if docs:
        attributes["__doc__"] = "\n\n".join(docs)
    return type(name, (functions.GenericFunction,), attributes)


for _name, _return_type, _doc in _FUNCTIONS:
    globals()[_name] = _make_function(_name, _return_type, _doc)

del _name, _return_type, _doc

_TABLE_FUNCTIONS = {}


def _table_function(name):
    cls = _TABLE_FUNCTIONS.get(name)
    if cls is None:
        cls = _make_function(
            name, None, f"ChemicaLite virtual table module ``{name}``."
        )
        _TABLE_FUNCTIONS[name] = cls
    return cls


def mol_prop_list(molecule):
    """Return the ``mol_prop_list`` table-valued function for a molecule.

    The returned alias exposes a ``property`` column::

        props = mol_prop_list(mol_from_smiles("CCO"))
        session.scalars(select(props.c.property)).all()
    """
    return _table_function("mol_prop_list")(molecule).table_valued(
        column("property", TEXT)
    )


def mol_replace_substructs(molecule, substructure, replacement):
    """Return the ``mol_replace_substructs`` table-valued function.

    The returned alias exposes a ``result`` column typed as :class:`Mol`::

        replaced = mol_replace_substructs(
            mol_from_smiles("CCO"),
            mol_from_smiles("C"),
            mol_from_smiles("N"),
        )
        session.scalars(select(replaced.c.result)).all()
    """
    return _table_function("mol_replace_substructs")(
        molecule, substructure, replacement
    ).table_valued(column("result", Mol))
