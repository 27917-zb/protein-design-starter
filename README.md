# protein-design-starter

> 从 PDB 文本到接触图与界面残基：生物工程本科转向 AI 蛋白设计的第一段代码。

这个仓库是 38 周学习计划 P0 阶段的产物，用三个小脚本回答三个问题：

- 一个 PDB 文件里到底有什么？
- 一条链内部，哪些残基在空间上挨着？
- 一个复合物里，两条链之间哪些残基在接触？

代码不依赖深度学习框架，只用了 `numpy`；目标不是“做出一个模型”，而是把结构生物学的直觉翻译成可复现的代码。

---

## 目录

```text
pdb处理/
├── pdb_stats.py              # PDB 基础统计 + 链内/链间 CA 接触
├── contact_map.py            # 单链 CA 接触图（N×N 0/1 矩阵）
├── interface.py              # 跨链界面残基对
├── missing_residues提取.py    # 从 REMARK 465 提取缺失残基（探索脚本）
├── color_h.py                # PyMOL 疏水着色脚本（Eisenberg scale）
├── 1ubq.pdb                  # 泛素，单链，76 残基（不提交）
├── 1YCR.pdb                  # MDM2–p53 肽复合物（不提交）
├── 1YCR_iface.csv            # interface.py 的输出示例
├── cartoon总体.png            # PyMOL cartoon 总览
├── surface疏水.png            # PyMOL 疏水表面
└── 界面残基高亮.png           # PyMOL 界面残基高亮
```

PDB 文件只放在本地，已写进 `.gitignore`；仓库里保留 CSV 和图片作为结果示例。

---

## 环境

- Python 3.12（conda 环境 `DL4proteins`）
- numpy
- PyMOL（只有 `color_h.py` 和出图需要，不是 Python 依赖）

```bash
conda activate DL4proteins
python --version
pip install numpy
```

没有 `requirements.txt`，因为核心依赖只有 numpy；环境信息写在这里，比锁一个空文件更有用。

---

## 数据

从 RCSB PDB 下载，放到本目录（不要提交到 Git）：

| 文件 | 内容 | 用途 |
|---|---|---|
| `1ubq.pdb` | 泛素，76 个残基，单链 | 接触图 |
| `1YCR.pdb` | MDM2 N 端结构域 + p53 转录激活肽 | 界面残基 |

下载方式：RCSB PDB 搜索 PDB ID → `Download Files` → `PDB Format`。

---

## 快速开始

所有命令都在本目录下执行。

### 1. PDB 基础统计

```bash
python pdb_stats.py
```

当前脚本把输入写死为同目录的 `1YCR.pdb`，输出：

```text
HETATM行数： 0
链A 8埃范围内相互作用CA数为： 368.0
链B 8埃范围内相互作用CA数为： 36.0
链A-B间，8埃内接触CA对数为： 28
```

- 链内接触：`((d < 8 Å).sum() - n) / 2`，去掉对角线和重复计数
- 链间接触：直接数 A–B 的 CA 对

> 这是第 2 周的探索版，还没有做成命令行参数；把 `1YCR.pdb` 换成 `sys.argv[1]` 是下一步（见“已知限制”）。

### 2. 接触图

```bash
python contact_map.py 1ubq.pdb --chain A --cutoff 8 --out 1ubq_contact.csv
```

输出两个文件：

- `1ubq_contact.csv`：76×76 的 0/1 矩阵，`1` 表示两个 CA 距离小于 8 Å
- `1ubq_contact_residues.csv`：矩阵第 i 行/列对应的链、残基号、插入码、残基名

预期：

```text
residues:76
shape:(76, 76), symmetric:True
contacts pairs:326
```

注意：脚本会把 326 对接触逐行打印出来；如果想少刷屏，可以重定向到文件：

```bash
python contact_map.py 1ubq.pdb --chain A --cutoff 8 --out 1ubq_contact.csv > contact_pairs.log
```

### 3. 界面残基

```bash
python interface.py 1YCR.pdb --cutoff 5 --out 1YCR_iface.csv
```

输出 `1YCR_iface.csv`，每行是一对跨链残基：

```csv
chain_a,res_a,resname_a,chain_b,res_b,resname_b,min_dist
A,100,TYR,B,29,ASN,2.68
A,54,LEU,B,23,TRP,2.83
A,72,GLN,B,19,PHE,3.02
```

预期：

```text
chains:A x B, cutoff:5.0A
pairs:48
A interface residues:24
B interface residues:11
```

B 链（p53 肽）的界面残基包含 **PHE19、TRP23、LEU26**——这正是 MDM2–p53 界面的三个经典疏水热点。

### 4. 缺失残基（探索脚本）

```bash
python missing_residues提取.py
```

从 PDB 的 `REMARK 465` 记录里提取未被解析的残基，当前同样写死读取 `1YCR.pdb`。

---

## PyMOL 出图

`color_h.py` 是按 Eisenberg 疏水标度给蛋白着色的 PyMOL 脚本（原始来源与标度值见文件头注释）。

在 PyMOL 命令行里：

```pymol
run color_h.py
load 1YCR.pdb
hide everything, solvent
show cartoon, polymer
color_h polymer

select interface, byres (chain A within 5 of chain B)
show sticks, interface
zoom interface
```

对应三张图：

- `cartoon总体.png`：整体 cartoon
- `surface疏水.png`：疏水表面（`color_h` + surface）
- `界面残基高亮.png`：界面残基 sticks

![1YCR 界面残基高亮](界面残基高亮.png)

---

## 方法口径

写报告或 README 时，口径比数字重要：

| 项目 | 定义 |
|---|---|
| 接触图 | CA–CA 距离 < 8 Å；单链内；对角线置 0；只取 `ATOM`，`altLoc` 为空白或 A |
| 界面 | 两个残基的**重原子**最小距离 < 5 Å；跨链；不算氢；只取 `ATOM` |
| 模型 | 只读第一个 `MODEL`（遇到 `ENDMDL` 停止） |
| 残基标识 | `(chain, resSeq, iCode)`，不能只用 `resSeq` |
| 氢原子 | 元素为 H，或元素列为空且原子名以 H 开头，均跳过 |

阈值不是圣经：接触图从 8 Å 改成 10 Å，接触数会明显变多；界面从 5 Å 改成 4 Å，界面残基会变少。报告里必须写清用的是 CA 还是重原子、阈值多少。

---

## 结果示例

| 结构 | 结果 |
|---|---|
| 1UBQ（单链，76 残基） | 8 Å CA 接触图 76×76，326 对接触 |
| 1YCR（A×B） | 5 Å 重原子界面：48 对残基对；A 链 24 个、B 链 11 个界面残基 |
| 1YCR（A×B） | 8 Å CA 链间接触：28 对；链内接触 A=368、B=36 |

这些数字来自本地 PDB 文件；从 RCSB 重新下载时，若结构版本、altLoc 或缺失残基不同，数字可能略有差异。

---

## 已知限制

1. `pdb_stats.py` 和 `missing_residues提取.py` 目前把输入写死为 `1YCR.pdb`，还没有 `argparse`。这是第 2 周的探索版，不是最终接口。
2. `contact_map.py` 会逐对打印所有接触，结构大时输出很长；后续可以加 `--quiet`。
3. `interface.py` 只解析 `ATOM`，不包含水、金属、糖链和配体；做金属酶或糖蛋白界面时需要扩展。
4. 所有分析都是**静态晶体结构**，不包含构象变化、动力学和结合自由能；接触/界面只是几何筛选，不是能量。
5. 1YCR 里的 p53 是肽段，不是完整折叠结构域，不能把它的界面统计当成所有蛋白界面的通用模板。
6. 阈值 5 Å / 8 Å 是常用起点，不是唯一正确值；换阈值要重新报告数字。

---

## 下一步

- 把 `pdb_stats.py` 改成 `python pdb_stats.py <pdb>`，输出链数、残基数、CA 数、HETATM 数、缺失残基列表
- 给 `contact_map.py` 加 `--plot`，直接画接触图热图
- 用 `interface.py` 批量跑 3–5 个复合物，比较不同阈值下界面残基数量的变化
- 进入第 4 周：读 de novo protein design 综述，把“设计到底在解决什么”写成一页笔记

---

## 参考

- RCSB PDB: https://www.rcsb.org/
- 1UBQ: https://www.rcsb.org/structure/1UBQ
- 1YCR: https://www.rcsb.org/structure/1YCR
- Eisenberg hydrophobicity scale: J. Mol. Biol. 179:125–142 (1984)
- PyMOL: https://pymol.org/

---

## 日志

- 2026-12-08：完成 PDB 解析与基础统计
- 2026-12-09：完成接触图与界面残基脚本，跑通 1UBQ / 1YCR
- 2026-12-10：完成 PyMOL 三张图，整理 README
