from rdkit import Chem, DataStructs
from sqlalchemy import func
from sqlalchemy.types import UserDefinedType

_BFP_HEADER = b"BFP\0"


def _encode_bfp(fingerprint) -> memoryview:
    bits = fingerprint.GetNumBits()
    payload = bytearray((bits + 7) // 8)
    for bit in fingerprint.GetOnBits():
        payload[bit // 8] |= 1 << (bit % 8)
    return memoryview(_BFP_HEADER + bytes(payload))


def _decode_bfp(value) -> DataStructs.ExplicitBitVect:
    raw = bytes(value)
    if not raw.startswith(_BFP_HEADER):
        raise ValueError("invalid BFP payload")
    payload = raw[len(_BFP_HEADER):]
    bits = len(payload) * 8
    fingerprint = DataStructs.ExplicitBitVect(bits)
    for index, byte in enumerate(payload):
        if not byte:
            continue
        for offset in range(8):
            if byte & (1 << offset):
                fingerprint.SetBit(index * 8 + offset)
    return fingerprint


class Mol(UserDefinedType):
    cache_ok = True

    def get_col_spec(self, **kw):
        return "mol"

    def bind_processor(self, dialect):
        def process(value):
            if value is None:
                return None
            if isinstance(value, str):
                mol = Chem.MolFromSmiles(value)
                if mol is None:
                    raise ValueError(f"invalid SMILES: {value!r}")
                return memoryview(mol.ToBinary())
            if isinstance(value, Chem.Mol):
                return memoryview(value.ToBinary())
            raise TypeError(f"expected str, Chem.Mol or None, got {type(value).__name__}")

        return process

    def bind_expression(self, bindvalue):
        return func.mol_from_binary_mol(bindvalue, type_=self)

    def column_expression(self, col):
        # ref https://groups.google.com/g/sqlalchemy/c/2nGwTuwkNxw?pli=1
        return func.mol_to_binary_mol(col, type_=self)

    def result_processor(self, dialect, coltype):
        def process(value):
            if value is None:
                return None
            return Chem.Mol(bytes(value))

        return process


class Bfp(UserDefinedType):
    cache_ok = True

    def get_col_spec(self, **kw):
        return "bfp"

    def bind_processor(self, dialect):
        def process(value):
            if value is None:
                return None
            if isinstance(value, (bytes, bytearray, memoryview)):
                return memoryview(value)
            if hasattr(value, "GetNumBits") and hasattr(value, "GetOnBits"):
                return _encode_bfp(value)
            raise TypeError(
                "expected RDKit fingerprint, bytes or None, "
                f"got {type(value).__name__}"
            )

        return process

    def result_processor(self, dialect, coltype):
        def process(value):
            if value is None:
                return None
            return _decode_bfp(value)

        return process
