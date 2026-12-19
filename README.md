# ChemicaLite ORM

基于 [razi](https://github.com/rvianello/razi) 和 [sqlmodel-rdkit-example](https://github.com/savvan0h/sqlmodel-rdkit-example) 开发的 SQLAlchemy ORM 扩展，使用 SQLite 的 RDKit cartridge（ChemicaLite）。

## 安装与开发环境

项目使用 [pixi](https://pixi.sh/) 管理环境；依赖包含仅通过 conda-forge 发布原生库的 `chemicalite`。

```bash
pixi install -e test
pixi run -e test pytest
```

普通使用：

```bash
pixi run -e default python
```

`pixi.toml` 声明了 RDKit、ChemicaLite 和 Python 约束。当前测试环境已验证 Python 3.12、SQLAlchemy 2.1、RDKit 2024.09 和 Chemicalite 2024.05。

## 使用

### 1. 定义模型并加载扩展

```python
from rdkit import Chem
from sqlalchemy import Integer, String, create_engine, event, select
from sqlalchemy.orm import DeclarativeBase, Mapped, mapped_column, sessionmaker

from chemicalite_orm.search import enable_chem_search
from chemicalite_orm.types import Mol


engine = create_engine("sqlite:///chemicalite.db")


@event.listens_for(engine, "connect")
def load_chemicalite(dbapi_conn, connection_record):
    dbapi_conn.enable_load_extension(True)
    dbapi_conn.load_extension("chemicalite")


Base = DeclarativeBase()


@enable_chem_search(mol_col="molecule", id_col="id", fp_bits=2048, fp_radius=2)
class Compound(Base):
    __tablename__ = "compound"

    id: Mapped[int] = mapped_column(Integer, primary_key=True)
    name: Mapped[str] = mapped_column(String, nullable=False)
    smiles: Mapped[str] = mapped_column(String, nullable=False)
    molecule: Mapped[Mol] = mapped_column(Mol, nullable=False)


Base.metadata.create_all(engine)
SessionLocal = sessionmaker(bind=engine)
```

`create_all` 会创建两个 `rdtree` 指纹索引表（`str_idx_compound` 和 `sim_idx_compound`）以及维护它们的触发器。

### 2. 插入、更新和删除

ORM 会自动维护索引：

```python
with SessionLocal() as session:
    session.add(Compound(name="ethanol", smiles="CCO", molecule="CCO"))
    session.add(Compound(name="ether", smiles="CCOC", molecule="CCOC"))
    session.commit()

    c = session.get(Compound, 1)
    c.molecule = Chem.MolFromSmiles("CCN")
    session.commit()

    session.delete(session.get(Compound, 1))
    session.commit()
```

如果绕过 ORM 批量导入（例如直接执行 SQL），请在导入后重建索引：

```python
with SessionLocal() as session:
    Compound.rebuild_index(session.connection())
    session.commit()
```

### 3. 子结构查询

```python
with SessionLocal() as session:
    stmt = select(Compound).where(Compound.has_substructure("c1ccccc1"))
    compounds = session.execute(stmt).scalars().all()

mols = [c.molecule for c in compounds[:10]]
Chem.Draw.MolsToGridImage(mols, molsPerRow=5)
```

查询使用 `rdtree_subset` 指纹索引做候选预筛选，再用 `mol_is_substruct` 精确确认，避免 pattern 指纹假阳性。

### 4. 相似性查询

```python
with SessionLocal() as session:
    stmt = select(Compound).where(Compound.similarity_to("CCO", 0.2))
    compounds = session.execute(stmt).scalars().all()
```

默认使用 Morgan 指纹（radius 2、2048 bits）和 Tanimoto 相似度：`rdtree_tanimoto` 做索引阈值检索，`bfp_tanimoto` 二次校验保证返回精确结果。返回结果未做排序；如需排序，可以在 Python 中按相似度排序，或在 SQL 中显式 `ORDER BY`。

![输出](./examples/images/5.png)

## 注意事项

- `molecule` 接受 SMILES 字符串或 `rdkit.Chem.Mol`；无效 SMILES 会抛出 `ValueError`。
- 子结构和相似性查询会校验输入；`threshold` 必须在 `0.0` 到 `1.0` 之间。
- 索引表和触发器由 `enable_chem_search` 自动创建，请不要手工修改 `str_idx_*` 和 `sim_idx_*`。
- 修改 `fp_bits` 或 `fp_radius` 后需要重建索引；已有索引可由 `rebuild_index` 重建。
- `rebuild_index` 需要传入 SQLAlchemy `Connection`，并跳过空 `molecule`（`NULL`）记录。
