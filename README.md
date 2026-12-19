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
    compounds = session.scalars(
        Compound.has_substructure("c1ccccc1")
        .order_by(Compound.name)
        .limit(10)
    ).all()

mols = [c.molecule for c in compounds[:10]]
Chem.Draw.MolsToGridImage(mols, molsPerRow=5)
```

查询使用 `rdtree_subset` 指纹索引做候选预筛选，再用 `mol_is_substruct` 精确确认，避免 pattern 指纹假阳性。

`has_substructure` 和 `similar_to` 返回的条件既可以直接作为 `WHERE` 条件，也可以直接开始一个模型查询。原来的写法仍然有效：

```python
stmt = select(Compound).where(Compound.has_substructure("c1ccccc1"))
```

条件对象支持 `.where()`、`.order_by()`、`.limit()`、`.offset()` 和 `.options()` 链式调用，并通过 `.select()` 返回完整的 SQLAlchemy `Select`。

### 4. 相似性查询

```python
with SessionLocal() as session:
    compounds = session.scalars(
        Compound.similar_to("CCO", 0.2)
        .where(Compound.name != "unknown")
        .order_by_similarity()
        .limit(10)
    ).all()
```

默认使用 Morgan 指纹（radius 2、2048 bits）和 Tanimoto 相似度：`rdtree_tanimoto` 做索引阈值检索，`bfp_tanimoto` 二次校验保证返回精确结果。`order_by_similarity()` 在 SQL 中按精确相似度降序排序，同分时按 `id` 升序，因此 `limit()` 得到的是真正的前 N 条；它只能用于 `similar_to()` 产生的查询。不排序时仍可像普通查询一样使用 `.order_by()`。

相似度查询的查询指纹只计算一次，再以参数绑定给 SQLite，避免在每个候选分子上重复执行 `mol_from_smiles` 和 `mol_morgan_bfp`。排序直接使用索引表中已经保存的指纹。

![输出](./examples/images/5.png)

## 注意事项

- `molecule` 接受 SMILES 字符串或 `rdkit.Chem.Mol`；无效 SMILES 会抛出 `ValueError`。
- 子结构和相似性查询会校验输入；`threshold` 必须在 `0.0` 到 `1.0` 之间。
- 索引表和触发器由 `enable_chem_search` 自动创建，请不要手工修改 `str_idx_*` 和 `sim_idx_*`。
- 修改 `fp_bits` 或 `fp_radius` 后需要重建索引；已有索引可由 `rebuild_index` 重建。
- `rebuild_index` 需要传入 SQLAlchemy `Connection`，并跳过空 `molecule`（`NULL`）记录。
- `fp_bits` 必须是 8 的倍数（ChemicaLite 的 `rdtree` 约束）；不合法时会在定义模型时抛出 `ValueError`。

## 查询性能基准

`benchmarks/benchmark_queries.py` 在同一批数据上交替运行改造前的原始 SQL 与新的查询接口，并核对两者返回的 id（包括前 10 名的顺序）完全一致。脚本接受包含 `smiles` 列的 gzip CSV：

```bash
pixi run -e test python benchmarks/benchmark_queries.py chembl_5thresh.csv.gz --limit 5000 --repeat 5
```

环境：WSL2 x86_64、AMD Ryzen 7 4800U、Python 3.12.16、SQLAlchemy 2.1.10、RDKit 2024.09.6、ChemicaLite 2024.05.1。数据为公开 ChEMBL 分子的 gzip CSV（`chembl_5thresh.csv.gz`，SHA-256 `84724fc5967c7e4a750d458bf9937b8bd0a9171f5b0b6b1551b7d70487b4295b`），按文件顺序取前 5000 个 RDKit 可解析的分子。使用内存 SQLite，载入和建索引耗时 5035 ms，不计入查询时间。

每次查询包含 SQL 执行和 ORM 对象加载；基线与新接口在同一数据库上先预热，再交替先后顺序各跑 5 次，取中位数。脚本断言基线与新接口返回的 id 集合一致，Top 10 断言 id 顺序一致。基线是改造前的原始 SQL；Top 10 基线需要在 `ORDER BY` 中从源分子的 `molecule` 重新计算候选指纹，新接口使用索引表已存的 `fp` 以及只计算一次的查询指纹。

**子结构查询（全部匹配，按 id 排序）**

| SMILES | 匹配数 | 基线 ms | 新接口 ms | 加速 |
|---|---:|---:|---:|---:|
| `c1ccccc1` | 4519 | 424.34 | 419.56 | 1.01× |
| `C(=O)O` | 732 | 82.32 | 80.16 | 1.03× |
| `CCN` | 4302 | 427.86 | 436.57 | 0.98× |
| `O` | 4582 | 515.79 | 509.07 | 1.01× |
| `C1CCNCC1` | 929 | 115.76 | 115.72 | 1.00× |
| `c1ccncc1` | 913 | 90.03 | 89.43 | 1.01× |

子结构查询保持原执行路径，只是可以直接链式构造查询；性能在测量波动范围内持平。

**相似度查询（全部匹配，按 id 排序）**

| 查询 | 阈值 | 匹配数 | 基线 ms | 新接口 ms | 加速 |
|---|---:|---:|---:|---:|---:|
| ethanol | 0.2 | 3 | 1.14 | 0.91 | 1.26× |
| benzene | 0.3 | 0 | 0.24 | 0.12 | 1.96× |
| aspirin | 0.2 | 133 | 8.17 | 7.77 | 1.05× |
| diethylamine | 0.3 | 0 | 0.28 | 0.17 | 1.64× |
| piperidine | 0.2 | 0 | 2.16 | 1.94 | 1.12× |
| dataset[0] | 0.2 | 612 | 37.52 | 36.89 | 1.02× |
| dataset[1250] | 0.2 | 365 | 24.82 | 24.15 | 1.03× |
| dataset[2500] | 0.2 | 90 | 7.48 | 7.04 | 1.06× |
| dataset[3750] | 0.2 | 117 | 8.16 | 7.68 | 1.06× |
| dataset[4999] | 0.2 | 276 | 16.84 | 16.29 | 1.03× |

无序相似度查询整体小幅改善；没有匹配的查询只耗时零点几毫秒，倍数主要用于观察开销变化，不能当作大查询加速。

**相似度 Top 10（精确分数降序，同分按 id）**

| 查询 | 匹配数 | 基线 ms | 新接口 ms | 加速 |
|---|---:|---:|---:|---:|
| ethanol | 3 | 1.31 | 0.88 | 1.48× |
| benzene | 0 | 0.31 | 0.14 | 2.19× |
| aspirin | 133 | 12.97 | 3.43 | 3.78× |
| diethylamine | 0 | 0.36 | 0.23 | 1.60× |
| piperidine | 0 | 2.19 | 1.98 | 1.11× |
| dataset[0] | 612 | 58.85 | 4.58 | 12.85× |
| dataset[1250] | 365 | 40.61 | 4.61 | 8.81× |
| dataset[2500] | 90 | 11.47 | 3.82 | 3.00× |
| dataset[3750] | 117 | 12.97 | 3.70 | 3.50× |
| dataset[4999] | 276 | 26.74 | 4.25 | 6.29× |

Top 10 的中位加速为 **3.25×**；匹配数 90 以上的查询为 3.0–12.9×。收益来自两点：查询指纹只在 Python 侧计算一次并以参数绑定；排序使用索引表中的指纹，不再逐候选从源分子重新生成指纹。分数仍是精确的 `bfp_tanimoto`，不是近似排序。

这是单机、单次数据集样本上的结果，用于验证优化方向和量级，不代表所有数据集或硬件的固定加速比。完整记录也保存在 [benchmarks/RESULTS.md](benchmarks/RESULTS.md)。
