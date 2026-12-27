"""MarkushStructure: immutable V3000-backed Markush/query structure.

The class is the project's primary representation for Markush and advanced
V3000 query structures. V3000 molfile text is its canonical serialization
format; parsing produces structured atoms, bonds, link nodes and R-group
definitions, while the original input text is preserved separately.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field, replace
from typing import Any, Dict, FrozenSet, Iterable, List, Mapping, Optional, Sequence, Tuple, Union

from rdkit import Chem
from rdkit.Chem import rdDepictor

__all__ = [
    "ConnectionTable",
    "LinkNode",
    "MarkushStructure",
    "RGroupDefinition",
    "RGroupMember",
    "RLogic",
    "V3000Atom",
    "V3000Bond",
    "V3000Error",
    "V3000GenerationError",
    "V3000ParseError",
    "V3000ValidationError",
    "ValidationReport",
    "validate_v3000",
]

_DEFAULT_COUNTS_LINE = "  0  0  0     0  0            999 V3000"
_V30_LINE_RE = re.compile(r"^M\s+V30(?:\s+(.*))?$")
_RLOGIC_RE = re.compile(r"^RLOGIC\s+(\d+)\s+(\d+)(?:\s+(.*))?$", re.IGNORECASE)
_QUERY_SYMBOLS = {"*", "A", "AH", "Q", "QH", "M", "MH", "X", "XH", "R#", "L"}


class V3000Error(ValueError):
    """Base error for V3000 generation, parsing and validation."""


class V3000ParseError(V3000Error):
    """Raised when V3000 input cannot be parsed."""


class V3000GenerationError(V3000Error):
    """Raised when a MarkushStructure cannot be serialized."""


class V3000ValidationError(V3000Error):
    """Raised when an edited MarkushStructure fails validation."""


def _tokenize_v30(text: str) -> List[str]:
    tokens = []
    buf = []
    stack = []
    quote = None
    pairs = {")": "(", "]": "[", "}": "{"}
    for char in text:
        if quote is not None:
            buf.append(char)
            if char == quote:
                quote = None
            continue
        if char in ("'", '"'):
            quote = char
            buf.append(char)
            continue
        if char in ("(", "[", "{"):
            stack.append(char)
            buf.append(char)
            continue
        if char in (")", "]", "}"):
            if stack and stack[-1] == pairs[char]:
                stack.pop()
            buf.append(char)
            continue
        if char.isspace() and not stack:
            if buf:
                tokens.append("".join(buf))
                buf = []
            continue
        buf.append(char)
    if buf:
        tokens.append("".join(buf))
    return tokens


def _parse_attributes(tokens: Sequence[str]) -> Tuple[Tuple[str, Optional[str]], ...]:
    attributes = []
    for token in tokens:
        if "=" in token:
            key, value = token.split("=", 1)
            attributes.append((key, value))
        else:
            attributes.append((token, None))
    return tuple(attributes)


def _format_attributes(
    attributes: Sequence[Tuple[str, Optional[str]]],
) -> List[str]:
    out = []
    for key, value in attributes:
        if value is None:
            out.append(key)
        else:
            out.append(f"{key}={value}")
    return out


def _format_number(value: float) -> str:
    text = f"{float(value):.6f}".rstrip("0").rstrip(".")
    if text in ("", "-0"):
        return "0"
    return text


def _parse_endpoints(value: Optional[str]) -> Optional[Tuple[int, ...]]:
    if value is None:
        return None
    match = re.match(r"^\(\s*(\d+)\s+(.*)\)\s*$", value.strip())
    if not match:
        return None
    count = int(match.group(1))
    numbers = tuple(int(item) for item in match.group(2).split())
    if len(numbers) != count:
        return None
    return numbers


@dataclass(frozen=True)
class V3000Atom:
    index: int
    symbol: str
    x: float = 0.0
    y: float = 0.0
    z: float = 0.0
    aamap: int = 0
    attributes: Tuple[Tuple[str, Optional[str]], ...] = ()

    def attribute(self, name: str) -> Optional[str]:
        wanted = name.upper()
        for key, value in self.attributes:
            if key.upper() == wanted:
                return value
        return None

    @property
    def rgroup_labels(self) -> Tuple[int, ...]:
        raw = self.attribute("RGROUPS")
        if raw is None:
            return ()
        numbers = [int(item) for item in re.findall(r"-?\d+", raw)]
        if not numbers:
            return ()
        count = numbers[0]
        return tuple(numbers[1 : 1 + count])

    @property
    def is_query_atom(self) -> bool:
        if self.symbol.startswith("["):
            return True
        if self.symbol in _QUERY_SYMBOLS:
            return True
        try:
            return Chem.GetPeriodicTable().GetAtomicNumber(self.symbol) <= 0
        except Exception:
            return True

    def with_attribute(self, key: str, value: Optional[str]) -> "V3000Atom":
        wanted = key.upper()
        attributes = [
            (k, v) for k, v in self.attributes if k.upper() != wanted
        ]
        attributes.append((key, value))
        return replace(self, attributes=tuple(attributes))


@dataclass(frozen=True)
class V3000Bond:
    index: int
    kind: int
    begin: int
    end: int
    attributes: Tuple[Tuple[str, Optional[str]], ...] = ()

    def attribute(self, name: str) -> Optional[str]:
        wanted = name.upper()
        for key, value in self.attributes:
            if key.upper() == wanted:
                return value
        return None

    @property
    def position_variation_endpoints(self) -> Optional[Tuple[int, ...]]:
        return _parse_endpoints(self.attribute("ENDPTS"))

    @property
    def is_position_variation(self) -> bool:
        return self.position_variation_endpoints is not None

    def with_attribute(self, key: str, value: Optional[str]) -> "V3000Bond":
        wanted = key.upper()
        attributes = [
            (k, v) for k, v in self.attributes if k.upper() != wanted
        ]
        attributes.append((key, value))
        return replace(self, attributes=tuple(attributes))


@dataclass(frozen=True)
class LinkNode:
    """A V3000 LINKNODE record.

    The integer tokens follow the V3000 LINKNODE syntax; the first token is
    the link-node id, the second is the repeat count, and the remaining
    tokens are the CTfile attachment/reference indices.
    """

    tokens: Tuple[int, ...]

    def __post_init__(self) -> None:
        tokens = tuple(int(token) for token in self.tokens)
        if len(tokens) < 2:
            raise ValueError("LINKNODE requires at least two integer tokens")
        object.__setattr__(self, "tokens", tokens)

    @property
    def link_index(self) -> int:
        return self.tokens[0]

    @property
    def repeat_count(self) -> int:
        return self.tokens[1]


@dataclass(frozen=True)
class ConnectionTable:
    atoms: Tuple[V3000Atom, ...] = ()
    bonds: Tuple[V3000Bond, ...] = ()
    link_nodes: Tuple[LinkNode, ...] = ()
    sgroup_lines: Tuple[str, ...] = ()
    collection_lines: Tuple[str, ...] = ()
    extra_lines: Tuple[str, ...] = ()
    sgroup_count: int = 0
    counts_tail: Tuple[int, ...] = (0, 0)

    @property
    def atom_by_id(self) -> Dict[int, V3000Atom]:
        return {atom.index: atom for atom in self.atoms}

    @property
    def bond_by_id(self) -> Dict[int, V3000Bond]:
        return {bond.index: bond for bond in self.bonds}


@dataclass(frozen=True)
class RLogic:
    if_then: int = 0
    rest_h: bool = False
    occurrence: str = ""


@dataclass(frozen=True)
class RGroupMember:
    table: ConnectionTable

    @property
    def atoms(self) -> Tuple[V3000Atom, ...]:
        return self.table.atoms

    @property
    def bonds(self) -> Tuple[V3000Bond, ...]:
        return self.table.bonds

    @property
    def attachment_points(self) -> Tuple[V3000Atom, ...]:
        return tuple(
            atom
            for atom in self.table.atoms
            if atom.attribute("ATTCHPT") is not None
        )

    @classmethod
    def from_smiles(cls, smiles: str) -> "RGroupMember":
        if not isinstance(smiles, str) or not smiles:
            raise ValueError("R-group member SMILES must be a non-empty string")
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise ValueError(f"invalid R-group member SMILES: {smiles!r}")
        return cls.from_mol(mol)

    @classmethod
    def from_mol(cls, mol: Chem.Mol) -> "RGroupMember":
        if not isinstance(mol, Chem.Mol):
            raise TypeError("R-group member must be an RDKit Mol")
        work = Chem.Mol(mol)
        dummy_indices = [
            atom.GetIdx() for atom in work.GetAtoms() if atom.GetAtomicNum() == 0
        ]
        if len(dummy_indices) != 1:
            raise ValueError(
                "R-group member must contain exactly one dummy '*' atom"
            )
        dummy_idx = dummy_indices[0]
        dummy = work.GetAtomWithIdx(dummy_idx)
        neighbors = [nbr.GetIdx() for nbr in dummy.GetNeighbors()]
        if len(neighbors) != 1:
            raise ValueError(
                "R-group member dummy atom must have exactly one bond"
            )
        old_attach_idx = neighbors[0]
        rw = Chem.RWMol(work)
        rw.RemoveAtom(dummy_idx)
        fragment = rw.GetMol()
        try:
            Chem.SanitizeMol(fragment)
        except Exception:
            pass
        new_attach_idx = old_attach_idx - (1 if old_attach_idx > dummy_idx else 0)
        table = _table_from_rdkit_mol(fragment)
        if new_attach_idx >= len(table.atoms):
            raise ValueError("could not locate R-group member attachment atom")
        atoms = list(table.atoms)
        atoms[new_attach_idx] = atoms[new_attach_idx].with_attribute(
            "ATTCHPT", "1"
        )
        return cls(table=replace(table, atoms=tuple(atoms)))


@dataclass(frozen=True)
class RGroupDefinition:
    label: int
    members: Tuple[RGroupMember, ...]
    logic: RLogic = field(default_factory=RLogic)

    def __post_init__(self) -> None:
        if isinstance(self.label, bool) or not isinstance(self.label, int) or self.label < 1:
            raise ValueError("R-group label must be a positive integer")
        if not isinstance(self.members, tuple):
            object.__setattr__(self, "members", tuple(self.members))
        if not isinstance(self.logic, RLogic):
            raise TypeError("logic must be an RLogic instance")


@dataclass(frozen=True)
class ValidationReport:
    errors: Tuple[str, ...] = ()
    warnings: Tuple[str, ...] = ()
    features: FrozenSet[str] = frozenset()

    @property
    def valid(self) -> bool:
        return not self.errors


class _Reader:
    def __init__(self, contents: Sequence[str]):
        self.contents = list(contents)
        self.index = 0

    def has_next(self) -> bool:
        return self.index < len(self.contents)

    def pop(self) -> str:
        if not self.has_next():
            raise V3000ParseError("unexpected end of V3000 input")
        content = self.contents[self.index]
        self.index += 1
        return content

    def push_back(self, content: str) -> None:
        self.index -= 1
        self.contents[self.index] = content


def _parse_ctab(
    reader: _Reader,
    *,
    strict: bool,
    max_atoms: int,
    max_bonds: int,
    first_content: Optional[str] = None,
) -> ConnectionTable:
    first = first_content if first_content is not None else reader.pop()
    if first.strip() != "BEGIN CTAB":
        raise V3000ParseError(f"expected BEGIN CTAB, got {first.strip()!r}")
    declared_counts = None
    atoms = []
    bonds = []
    link_nodes = []
    sgroup_lines = []
    collection_lines = []
    extra_lines = []
    while True:
        content = reader.pop()
        stripped = content.strip()
        if stripped == "END CTAB":
            break
        if stripped.startswith("COUNTS "):
            tokens = stripped.split()[1:]
            try:
                declared_counts = tuple(int(token) for token in tokens)
            except ValueError as exc:
                raise V3000ParseError(f"invalid COUNTS line: {stripped!r}") from exc
            if len(declared_counts) < 3:
                raise V3000ParseError(f"invalid COUNTS line: {stripped!r}")
        elif stripped == "BEGIN ATOM":
            while True:
                line = reader.pop()
                if line.strip() == "END ATOM":
                    break
                tokens = _tokenize_v30(line)
                if len(tokens) < 6:
                    raise V3000ParseError(f"invalid ATOM line: {line.strip()!r}")
                try:
                    index = int(tokens[0])
                    x = float(tokens[2])
                    y = float(tokens[3])
                    z = float(tokens[4])
                    aamap = int(tokens[5])
                except ValueError as exc:
                    raise V3000ParseError(f"invalid ATOM line: {line.strip()!r}") from exc
                atoms.append(
                    V3000Atom(
                        index=index,
                        symbol=tokens[1],
                        x=x,
                        y=y,
                        z=z,
                        aamap=aamap,
                        attributes=_parse_attributes(tokens[6:]),
                    )
                )
                if len(atoms) > max_atoms:
                    raise V3000ParseError("V3000 atom limit exceeded")
        elif stripped == "BEGIN BOND":
            while True:
                line = reader.pop()
                if line.strip() == "END BOND":
                    break
                tokens = _tokenize_v30(line)
                if len(tokens) < 4:
                    raise V3000ParseError(f"invalid BOND line: {line.strip()!r}")
                try:
                    index = int(tokens[0])
                    kind = int(tokens[1])
                    begin = int(tokens[2])
                    end = int(tokens[3])
                except ValueError as exc:
                    raise V3000ParseError(f"invalid BOND line: {line.strip()!r}") from exc
                bonds.append(
                    V3000Bond(
                        index=index,
                        kind=kind,
                        begin=begin,
                        end=end,
                        attributes=_parse_attributes(tokens[4:]),
                    )
                )
                if len(bonds) > max_bonds:
                    raise V3000ParseError("V3000 bond limit exceeded")
        elif stripped == "BEGIN SGROUP":
            while True:
                line = reader.pop()
                if line.strip() == "END SGROUP":
                    break
                sgroup_lines.append(line.strip())
        elif stripped == "BEGIN COLLECTION":
            while True:
                line = reader.pop()
                if line.strip() == "END COLLECTION":
                    break
                collection_lines.append(line.strip())
        elif stripped.startswith("LINKNODE "):
            tokens = stripped.split()[1:]
            try:
                numbers = tuple(int(token) for token in tokens)
            except ValueError as exc:
                raise V3000ParseError(f"invalid LINKNODE line: {stripped!r}") from exc
            try:
                link_nodes.append(LinkNode(numbers))
            except ValueError as exc:
                raise V3000ParseError(str(exc)) from exc
        else:
            if strict:
                raise V3000ParseError(f"unsupported V3000 CTAB line: {stripped!r}")
            extra_lines.append(content.strip())
    if declared_counts is None:
        if strict:
            raise V3000ParseError("V3000 CTAB is missing COUNTS")
        sgroup_count = len(sgroup_lines)
        counts_tail = (0, 0)
    else:
        if strict:
            if declared_counts[0] != len(atoms):
                raise V3000ParseError(
                    f"COUNTS declares {declared_counts[0]} atoms, found {len(atoms)}"
                )
            if declared_counts[1] != len(bonds):
                raise V3000ParseError(
                    f"COUNTS declares {declared_counts[1]} bonds, found {len(bonds)}"
                )
        sgroup_count = declared_counts[2]
        counts_tail = tuple(declared_counts[3:]) if len(declared_counts) > 3 else (0, 0)
    return ConnectionTable(
        atoms=tuple(atoms),
        bonds=tuple(bonds),
        link_nodes=tuple(link_nodes),
        sgroup_lines=tuple(sgroup_lines),
        collection_lines=tuple(collection_lines),
        extra_lines=tuple(extra_lines),
        sgroup_count=sgroup_count,
        counts_tail=counts_tail,
    )


def _parse_rlogic(content: str) -> RLogic:
    match = _RLOGIC_RE.match(content.strip())
    if not match:
        raise V3000ParseError(f"invalid RLOGIC line: {content.strip()!r}")
    occurrence = (match.group(3) or "").strip()
    if len(occurrence) >= 2 and occurrence[0] == occurrence[-1] == '"':
        occurrence = occurrence[1:-1]
    return RLogic(
        if_then=int(match.group(1)),
        rest_h=int(match.group(2)) == 1,
        occurrence=occurrence,
    )


def _split_molblock(text: str) -> Tuple[Tuple[str, ...], str, List[str], bool]:
    if not isinstance(text, str) or not text.strip():
        raise V3000ParseError("V3000 molblock must be a non-empty string")
    lines = text.replace("\r\n", "\n").replace("\r", "\n").split("\n")
    counts_idx = None
    for idx, line in enumerate(lines[:10]):
        if line.rstrip().upper().endswith("V3000"):
            counts_idx = idx
            break
    if counts_idx is None:
        raise V3000ParseError("V3000 counts line was not found")
    header = tuple(lines[:counts_idx])
    if len(header) < 3:
        header = header + ("",) * (3 - len(header))
    counts_line = lines[counts_idx]
    logical = []
    saw_end = False
    idx = counts_idx + 1
    while idx < len(lines):
        line = lines[idx].rstrip()
        stripped = line.strip()
        if not stripped:
            idx += 1
            continue
        if stripped.upper() in ("M  END", "M END", "$$$$"):
            saw_end = True
            break
        match = _V30_LINE_RE.match(line)
        if not match:
            raise V3000ParseError(f"unexpected line in V3000 molblock: {line!r}")
        content = match.group(1) or ""
        while content.endswith("-") and idx + 1 < len(lines):
            idx += 1
            next_match = _V30_LINE_RE.match(lines[idx].rstrip())
            if not next_match:
                raise V3000ParseError("V3000 continuation line is malformed")
            content = content[:-1] + (next_match.group(1) or "")
        logical.append(content)
        idx += 1
    if not saw_end:
        raise V3000ParseError("V3000 molblock is missing M  END")
    return header, counts_line, logical, saw_end


@dataclass(frozen=True)
class MarkushStructure:
    header: Tuple[str, ...]
    table: ConnectionTable
    rgroup_definitions: Tuple[RGroupDefinition, ...] = ()
    original_v3000: str = field(default="", compare=False, repr=False)
    counts_line: str = field(default=_DEFAULT_COUNTS_LINE, compare=False, repr=False)
    extra_top_lines: Tuple[str, ...] = ()

    @property
    def name(self) -> str:
        return self.header[0] if self.header else ""

    @property
    def atoms(self) -> Tuple[V3000Atom, ...]:
        return self.table.atoms

    @property
    def bonds(self) -> Tuple[V3000Bond, ...]:
        return self.table.bonds

    @property
    def link_nodes(self) -> Tuple[LinkNode, ...]:
        return self.table.link_nodes

    @property
    def rgroups(self) -> Dict[int, RGroupDefinition]:
        return {
            definition.label: definition
            for definition in self.rgroup_definitions
        }

    @classmethod
    def from_v3000(
        cls,
        text: str,
        *,
        strict: bool = True,
        max_atoms: int = 10000,
        max_bonds: int = 10000,
        max_rgroup_members: int = 1000,
    ) -> "MarkushStructure":
        header, counts_line, logical, _ = _split_molblock(text)
        reader = _Reader(logical)
        table = _parse_ctab(
            reader,
            strict=strict,
            max_atoms=max_atoms,
            max_bonds=max_bonds,
        )
        rgroups = []
        extra_top = []
        while reader.has_next():
            content = reader.pop()
            stripped = content.strip()
            if stripped.startswith("BEGIN RGROUP "):
                parts = stripped.split()
                if len(parts) != 3 or not parts[2].isdigit() or int(parts[2]) < 1:
                    raise V3000ParseError(f"invalid RGROUP header: {stripped!r}")
                label = int(parts[2])
                logic = RLogic()
                members = []
                while True:
                    inner = reader.pop()
                    inner_stripped = inner.strip()
                    if inner_stripped == "END RGROUP":
                        break
                    if inner_stripped.startswith("RLOGIC"):
                        logic = _parse_rlogic(inner)
                    elif inner_stripped == "BEGIN CTAB":
                        member_table = _parse_ctab(
                            reader,
                            strict=strict,
                            max_atoms=max_atoms,
                            max_bonds=max_bonds,
                            first_content=inner,
                        )
                        members.append(RGroupMember(table=member_table))
                        if len(members) > max_rgroup_members:
                            raise V3000ParseError("R-group member limit exceeded")
                    else:
                        raise V3000ParseError(
                            f"unexpected line inside RGROUP: {inner_stripped!r}"
                        )
                if any(d.label == label for d in rgroups):
                    raise V3000ParseError(f"duplicate RGROUP definition {label}")
                rgroups.append(
                    RGroupDefinition(
                        label=label,
                        members=tuple(members),
                        logic=logic,
                    )
                )
            elif strict:
                raise V3000ParseError(
                    f"unexpected top-level V3000 line: {stripped!r}"
                )
            else:
                extra_top.append(stripped)
        return cls(
            header=header,
            table=table,
            rgroup_definitions=tuple(rgroups),
            original_v3000=text,
            counts_line=counts_line,
            extra_top_lines=tuple(extra_top),
        )

    @classmethod
    def from_mol(
        cls,
        mol: Chem.Mol,
        *,
        rgroups: Optional[Mapping[Union[int, str], Any]] = None,
        name: Optional[str] = None,
        logic: Optional[Mapping[int, RLogic]] = None,
    ) -> "MarkushStructure":
        if not isinstance(mol, Chem.Mol):
            raise TypeError("mol must be an RDKit Mol")
        table = _table_from_rdkit_mol(mol)
        header = list(("", "  chemicalite-orm", ""))
        if name is not None:
            header[0] = name
        structure = cls(header=tuple(header), table=table)
        if rgroups:
            for raw_label, raw_members in rgroups.items():
                label = int(raw_label)
                rlogic = logic.get(label) if logic else None
                structure = structure.with_rgroup(
                    label, raw_members, logic=rlogic
                )
        report = structure.validate()
        if report.errors:
            raise V3000ValidationError("; ".join(report.errors))
        return structure

    @classmethod
    def from_smiles(
        cls,
        smiles: str,
        *,
        rgroups: Optional[Mapping[Union[int, str], Any]] = None,
        name: Optional[str] = None,
        logic: Optional[Mapping[int, RLogic]] = None,
    ) -> "MarkushStructure":
        if not isinstance(smiles, str) or not smiles:
            raise ValueError("smiles must be a non-empty string")
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise ValueError(f"invalid SMILES: {smiles!r}")
        return cls.from_mol(
            mol, rgroups=rgroups, name=name, logic=logic
        )

    def to_v3000(
        self,
        *,
        canonical: bool = True,
        line_ending: str = "\n",
    ) -> str:
        if not canonical and self.original_v3000:
            text = self.original_v3000
        else:
            text = self._render_v3000()
        if line_ending != "\n":
            text = text.replace("\n", line_ending)
        return text

    def _render_v3000(self) -> str:
        header = list(self.header)
        if len(header) < 3:
            header.extend([""] * (3 - len(header)))
        lines = list(header)
        lines.append(self.counts_line or _DEFAULT_COUNTS_LINE)
        _render_ctab(self.table, lines)
        for definition in self.rgroup_definitions:
            lines.append(f"M  V30 BEGIN RGROUP {definition.label}")
            logic = definition.logic
            logic_parts = ["M  V30 RLOGIC", str(logic.if_then), str(int(logic.rest_h))]
            if logic.occurrence:
                logic_parts.append(logic.occurrence)
            lines.append(" ".join(logic_parts))
            for member in definition.members:
                _render_ctab(member.table, lines)
            lines.append("M  V30 END RGROUP")
        for extra in self.extra_top_lines:
            lines.append("M  V30 " + extra)
        lines.append("M  END")
        return "\n".join(lines) + "\n"

    def validate(self) -> ValidationReport:
        errors = []
        warnings = []

        def validate_table(table: ConnectionTable, prefix: str) -> None:
            atom_ids = []
            for atom in table.atoms:
                if atom.index < 1:
                    errors.append(f"{prefix}: atom index must be positive")
                if atom.index in atom_ids:
                    errors.append(f"{prefix}: duplicate atom index {atom.index}")
                atom_ids.append(atom.index)
            if atom_ids and atom_ids != list(range(1, len(atom_ids) + 1)):
                warnings.append(f"{prefix}: atom indices are not contiguous from 1")
            atom_set = set(atom_ids)
            bond_ids = []
            for bond in table.bonds:
                if bond.index in bond_ids:
                    errors.append(f"{prefix}: duplicate bond index {bond.index}")
                bond_ids.append(bond.index)
                if bond.begin not in atom_set:
                    errors.append(
                        f"{prefix}: bond {bond.index} references missing atom {bond.begin}"
                    )
                if bond.end not in atom_set:
                    errors.append(
                        f"{prefix}: bond {bond.index} references missing atom {bond.end}"
                    )
                endpoints = bond.position_variation_endpoints
                if endpoints is not None:
                    missing = [item for item in endpoints if item not in atom_set]
                    if missing:
                        errors.append(
                            f"{prefix}: bond {bond.index} position variation "
                            f"references missing atoms {missing}"
                        )
            if table.link_nodes:
                for link in table.link_nodes:
                    if len(link.tokens) < 2:
                        errors.append(f"{prefix}: malformed LINKNODE record")
            if table.sgroup_lines and table.sgroup_count != len(table.sgroup_lines):
                warnings.append(
                    f"{prefix}: SGROUP count is {table.sgroup_count}, "
                    f"found {len(table.sgroup_lines)} lines"
                )

        validate_table(self.table, "root")
        seen_labels = set()
        for definition in self.rgroup_definitions:
            if definition.label in seen_labels:
                errors.append(f"duplicate R-group definition {definition.label}")
            seen_labels.add(definition.label)
            if not definition.members:
                errors.append(
                    f"R-group {definition.label} has no member definitions"
                )
            for member_idx, member in enumerate(definition.members, 1):
                validate_table(
                    member.table,
                    f"R-group {definition.label} member {member_idx}",
                )
                if not member.atoms:
                    errors.append(
                        f"R-group {definition.label} member {member_idx} is empty"
                    )
                elif not member.attachment_points:
                    warnings.append(
                        f"R-group {definition.label} member {member_idx} "
                        "has no ATTCHPT attachment point"
                    )
        referenced = set()
        for atom in self.table.atoms:
            referenced.update(atom.rgroup_labels)
            if atom.symbol.upper() in ("R#", "R") and not atom.rgroup_labels:
                warnings.append(
                    f"root atom {atom.index} uses R label without RGROUPS"
                )
        missing_defs = sorted(label for label in referenced if label not in seen_labels)
        if missing_defs:
            warnings.append(
                f"R-group labels without definitions: {missing_defs}"
            )
        return ValidationReport(
            errors=tuple(errors),
            warnings=tuple(warnings),
            features=self.features,
        )

    @property
    def features(self) -> FrozenSet[str]:
        features = set()
        tables = [self.table]
        for definition in self.rgroup_definitions:
            tables.extend(member.table for member in definition.members)
        for table in tables:
            for atom in table.atoms:
                if atom.is_query_atom:
                    features.add("query_atoms")
                if atom.symbol.startswith("["):
                    features.add("atom_lists")
                if atom.symbol == "R#" or atom.rgroup_labels:
                    features.add("r_groups")
                if atom.attribute("ATTCHPT") is not None:
                    features.add("attachment_points")
                if atom.attribute("CHG") not in (None, "0"):
                    features.add("charges")
                if atom.attribute("MASS") is not None:
                    features.add("isotopes")
            for bond in table.bonds:
                if bond.position_variation_endpoints is not None:
                    features.add("position_variation")
                if bond.attribute("TOPO") is not None or bond.attribute("ENDPTS") is not None:
                    features.add("query_bonds")
            if table.link_nodes:
                features.add("link_nodes")
            if table.sgroup_lines:
                features.add("sgroups")
                if any(
                    "SMARTSQ" in line.upper() for line in table.sgroup_lines
                ):
                    features.add("query_atoms")
            if table.collection_lines:
                features.add("enhanced_stereo")
        if self.rgroup_definitions:
            features.add("r_group_definitions")
            if any(d.logic != RLogic() for d in self.rgroup_definitions):
                features.add("r_logic")
        return frozenset(features)

    def with_rgroup(
        self,
        label: int,
        members: Union[Sequence[Any], RGroupDefinition],
        *,
        logic: Optional[RLogic] = None,
    ) -> "MarkushStructure":
        definition = _normalize_rgroup_definition(label, members, logic)
        updated = []
        replaced = False
        for existing in self.rgroup_definitions:
            if existing.label == definition.label:
                updated.append(definition)
                replaced = True
            else:
                updated.append(existing)
        if not replaced:
            updated.append(definition)
        structure = replace(
            self,
            rgroup_definitions=tuple(updated),
            original_v3000="",
        )
        report = structure.validate()
        if report.errors:
            raise V3000ValidationError("; ".join(report.errors))
        return structure

    def with_position_variation_bond(
        self,
        bond_index: int,
        endpoints: Sequence[int],
        *,
        attach: str = "ANY",
    ) -> "MarkushStructure":
        endpoints_tuple = tuple(int(item) for item in endpoints)
        if not endpoints_tuple:
            raise ValueError("position variation endpoints cannot be empty")
        if not isinstance(attach, str) or not attach:
            raise ValueError("attach must be a non-empty string")
        bonds = []
        found = False
        for bond in self.table.bonds:
            if bond.index == bond_index:
                found = True
                attributes = [
                    (key, value)
                    for key, value in bond.attributes
                    if key.upper() not in ("ENDPTS", "ATTACH")
                ]
                attributes.append(
                    (
                        "ENDPTS",
                        f"({len(endpoints_tuple)} "
                        + " ".join(str(item) for item in endpoints_tuple)
                        + ")",
                    )
                )
                attributes.append(("ATTACH", attach))
                bonds.append(replace(bond, attributes=tuple(attributes)))
            else:
                bonds.append(bond)
        if not found:
            raise ValueError(f"bond {bond_index} does not exist")
        structure = replace(
            self,
            table=replace(self.table, bonds=tuple(bonds)),
            original_v3000="",
        )
        report = structure.validate()
        if report.errors:
            raise V3000ValidationError("; ".join(report.errors))
        return structure

    def with_link_node(self, tokens: Union[LinkNode, Sequence[int]]) -> "MarkushStructure":
        link = tokens if isinstance(tokens, LinkNode) else LinkNode(tuple(tokens))
        structure = replace(
            self,
            table=replace(
                self.table,
                link_nodes=self.table.link_nodes + (link,),
            ),
            original_v3000="",
        )
        report = structure.validate()
        if report.errors:
            raise V3000ValidationError("; ".join(report.errors))
        return structure


def _normalize_rgroup_definition(
    label: int,
    members: Union[Sequence[Any], RGroupDefinition],
    logic: Optional[RLogic],
) -> RGroupDefinition:
    if isinstance(members, RGroupDefinition):
        if members.label != label:
            raise ValueError("RGroupDefinition label does not match argument")
        if logic is not None and logic != members.logic:
            return replace(members, logic=logic)
        return members
    if isinstance(members, (str, Chem.Mol)):
        raise TypeError("members must be a sequence of fragments or RGroupDefinition")
    normalized_members = []
    for member in members:
        if isinstance(member, RGroupMember):
            normalized_members.append(member)
        elif isinstance(member, str):
            normalized_members.append(RGroupMember.from_smiles(member))
        elif isinstance(member, Chem.Mol):
            normalized_members.append(RGroupMember.from_mol(member))
        else:
            raise TypeError(
                "R-group members must be SMILES strings, RDKit Mols or RGroupMember"
            )
    return RGroupDefinition(
        label=label,
        members=tuple(normalized_members),
        logic=logic if logic is not None else RLogic(),
    )


def _table_from_rdkit_mol(mol: Chem.Mol) -> ConnectionTable:
    if not isinstance(mol, Chem.Mol):
        raise TypeError("mol must be an RDKit Mol")
    work = Chem.Mol(mol)
    if work.GetNumConformers() == 0:
        rdDepictor.Compute2DCoords(work)
    for atom in work.GetAtoms():
        if (
            atom.GetAtomicNum() == 0
            and atom.GetAtomMapNum() > 0
            and not atom.HasProp("_MolFileRLabel")
        ):
            atom.SetProp("_MolFileRLabel", str(atom.GetAtomMapNum()))
            atom.SetAtomMapNum(0)
    try:
        molblock = Chem.MolToMolBlock(work, forceV3000=True)
    except Exception:
        molblock = Chem.MolToMolBlock(work, forceV3000=True, kekulize=False)
    parsed = MarkushStructure.from_v3000(molblock, strict=False)
    return parsed.table


def _render_ctab(table: ConnectionTable, lines: List[str]) -> None:
    lines.append("M  V30 BEGIN CTAB")
    counts = [
        len(table.atoms),
        len(table.bonds),
        table.sgroup_count if table.sgroup_count else len(table.sgroup_lines),
    ] + list(table.counts_tail)
    lines.append("M  V30 COUNTS " + " ".join(str(item) for item in counts))
    lines.append("M  V30 BEGIN ATOM")
    for atom in table.atoms:
        parts = [
            "M  V30",
            str(atom.index),
            atom.symbol,
            _format_number(atom.x),
            _format_number(atom.y),
            _format_number(atom.z),
            str(atom.aamap),
        ]
        parts.extend(_format_attributes(atom.attributes))
        lines.append(" ".join(parts))
    lines.append("M  V30 END ATOM")
    lines.append("M  V30 BEGIN BOND")
    for bond in table.bonds:
        parts = [
            "M  V30",
            str(bond.index),
            str(bond.kind),
            str(bond.begin),
            str(bond.end),
        ]
        parts.extend(_format_attributes(bond.attributes))
        lines.append(" ".join(parts))
    lines.append("M  V30 END BOND")
    for link in table.link_nodes:
        lines.append(
            "M  V30 LINKNODE " + " ".join(str(token) for token in link.tokens)
        )
    if table.sgroup_lines:
        lines.append("M  V30 BEGIN SGROUP")
        for line in table.sgroup_lines:
            lines.append("M  V30 " + line.strip())
        lines.append("M  V30 END SGROUP")
    if table.collection_lines:
        lines.append("M  V30 BEGIN COLLECTION")
        for line in table.collection_lines:
            lines.append("M  V30 " + line.strip())
        lines.append("M  V30 END COLLECTION")
    for line in table.extra_lines:
        lines.append("M  V30 " + line.strip())
    lines.append("M  V30 END CTAB")


def validate_v3000(
    text: str,
    *,
    strict: bool = True,
    max_atoms: int = 10000,
    max_bonds: int = 10000,
    max_rgroup_members: int = 1000,
) -> ValidationReport:
    """Validate V3000 text and report errors, warnings and detected features."""
    try:
        structure = MarkushStructure.from_v3000(
            text,
            strict=strict,
            max_atoms=max_atoms,
            max_bonds=max_bonds,
            max_rgroup_members=max_rgroup_members,
        )
    except V3000Error as exc:
        return ValidationReport(errors=(str(exc),))
    return structure.validate()
