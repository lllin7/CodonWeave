![CodonWeave](docs/logo.svg)

# CodonWeave

**面向大肠杆菌表达、约束感知的多目标密码子优化开源工具。**

[![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)](pyproject.toml)
[![Dependencies](https://img.shields.io/badge/runtime%20dependencies-0-35d0ba)](pyproject.toml)
[![License](https://img.shields.io/badge/license-MIT-ffb44c)](LICENSE)
[![Tests](https://img.shields.io/badge/tests-24%20passed-2ea44f)](tests/test_codonweave.py)

CodonWeave（密码子编织）是一个只用 Python 标准库实现的密码子优化工具。它把常用克隆位点、
SD-like motif、同聚物、GC 区间和自定义禁用片段作为**硬约束**，在束搜索过程中逐位检查，而不是
在生成序列后再做“找位点—替换—重新检查”的修补。目标函数同时考虑密码子适应指数（CAI）、
GC 目标偏离和 8-mer 重复率，并输出多个满足多样性要求的设计以及 Pareto 标记。

- 项目主页/源码：本目录
- 算法细节：[docs/ALGORITHM.md](docs/ALGORITHM.md)
- 基准数据：[benchmark/summary.md](benchmark/summary.md)
- 示例输入：[examples/gfp.fasta](examples/gfp.fasta)
- 示例输出：[examples/gfp_demo](examples/gfp_demo)
- 许可协议：[MIT](LICENSE)

## 1. 项目背景

DNA 编码序列设计是合成生物学、代谢工程和重组蛋白表达中的基础环节。同一蛋白可以选择大量
同义密码子，但不同编码方式可能带来不同的翻译效率、GC 偏差和重复序列风险。常见的课堂或
脚本实现往往直接选用每个氨基酸的最优密码子，或者只在最后检查一次限制性内切酶位点。这样
做有两个问题：

1. 只有 CAI 一个目标，容易产生 GC 偏高、低复杂度重复较多的序列；
2. 最后再做位点替换会破坏已经优化的密码子，且替换后可能引入新的位点。

CodonWeave 把该问题建模成一个带硬约束的组合优化问题：在每一步扩展密码子时就检查约束，
同时用可解释的 CAI、GC 和重复率三个目标做束搜索，最终给出多个可供实验者权衡的设计。

## 2. 主要特性

- **约束在搜索中生效**：20 条克隆位点相关 motif（含 BsaI、BsmBI 的反向互补）、3 条 SD-like
  模式、同聚物限制、任意自定义 motif 和 GC 上下界均为硬约束。
- **多目标**：最终目标为 CAI、GC 目标偏离和 8-mer 重复率；可调整 `--repeat-weight` 与
  `--gc-weight`。
- **多种设计**：默认输出最多 5 条，候选间最小汉明距离约为 DNA 长度的 0.5%；不足时明确返回
  较少设计，而不是重复输出相同序列。
- **Pareto 分析**：在最终束上计算三目标 Pareto 前沿并标记每条设计是否位于前沿。
- **独立审计**：优化结束后用独立的 `audit_design` 重新检查翻译结果、GC、motif 和同聚物。
- **零运行时依赖**：只需要 Python 3.10+ 标准库；适合课程、离线环境和轻量集群。
- **可复现**：确定性算法；基准脚本支持随机种子；报告记录全部参数、约束集合和密码子表信息。
- **可用接口**：命令行、Python API、JSON 报告、FASTA 序列和 CSV 摘要。

## 3. 安装

要求 Python 3.10 或更高版本，不需要第三方 Python 包。

```powershell
cd CodonWeave
python -m pip install -e .
```

安装后可直接使用 `codonweave` 命令。如果不想安装，也可以把 `src` 加入 `PYTHONPATH`：

```powershell
# PowerShell
$env:PYTHONPATH = "src"
python -m codonweave info

# Bash / zsh
PYTHONPATH=src python -m codonweave info
```

确认安装：

```text
CodonWeave 0.1.0
Codon table: Escherichia coli W3110
Source: Kazusa Codon Usage Database, E. coli W3110, 4332 CDS / 1,372,057 codons; ...
Default hard constraints: 27 motifs, max homopolymer=5, E. coli W3110 standard-code table
Default GC window: 0.30-0.70; target 0.50
```

## 4. 快速开始

优化示例绿色荧光蛋白 GFP（238 aa）：

```powershell
codonweave optimize -i examples/gfp.fasta -o examples/gfp_demo --top 5
```

仅使用源码路径时：

```powershell
$env:PYTHONPATH = "src"
python -m codonweave optimize -i examples/gfp.fasta -o examples/gfp_demo --top 5
```

典型输出（具体时间随机器变化）：

```text
CodonWeave 0.1.0 | table: Escherichia coli W3110 | proteins: 1 | beam: 64
  GFP: length=238 aa, designs=3, CAI=0.9940, GC=0.4930, dup8=0.05516, 0.10s
  summary CSV: examples\gfp_demo\summary.csv
  output directory: examples\gfp_demo
```

默认设置下，GFP 在普通笔记本上的运行时间小于 1 秒。更长的蛋白（如 1024 aa 的 LacZ）
可能需要数秒。`--beam` 增大通常改善搜索质量，但会增加运行时间和内存。

指定 GC 区间、增加禁用 motif 并导出 CSV：

```powershell
codonweave optimize -i examples/gfp.fasta -o output/gfp_gc60 `
  --gc-min 0.30 --gc-max 0.70 --gc-target 0.60 `
  --forbid TTAATTAA --forbid GCATGC `
  --repeat-weight 0.2 --beam 128 --top 5 `
  --csv output/gfp_gc60/summary.csv
```

查看全部参数：

```powershell
codonweave optimize --help
```

## 5. 输入与输出

### 5.1 输入

输入为蛋白序列的 FASTA 文件，也支持最简单的“一行序列”纯文本。序列使用单字母氨基酸代码，
空白和换行会被忽略；末尾的 `*` 会被去除，内部终止密码子会被拒绝。每个 FASTA 记录会生成
一个独立的优化报告。示例：

```text
>GFP P42212 green fluorescent protein
MSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGKLTLKFICTTGKLPVPWPTL...
```

### 5.2 输出

对每条输入记录 `NAME`，`-o` 指定的目录中会生成：

| 文件 | 内容 |
| --- | --- |
| `NAME.report.json` | 完整报告：蛋白、密码子表、约束集合、参数、搜索统计和每条设计 |
| `NAME.designs.fasta` | 所有设计按排名写为 FASTA，序列名为 `NAME_design1` 等 |
| `summary.csv`（可选，需 `--csv`） | 每条设计一行的表格，便于 Excel 或 pandas 读取 |

报告中每条设计的字段：

| 字段 | 含义 |
| --- | --- |
| `rank` | 按最终分数排序的排名，从 1 开始 |
| `sequence` | 编码 DNA，5'→3' |
| `score` | 最终多目标分数 |
| `cai` | 对内置/自定义密码子表计算的 CAI |
| `gc` | GC 含量 |
| `gc_deviation` | 与 `gc_target` 的绝对偏差 |
| `duplicate_kmer_rate` | 8-mer（或 `--kmer`）重复窗口数 / 总窗口数 |
| `duplicate_kmers`, `total_kmers` | 重复窗口数与总窗口数 |
| `forbidden_motifs` | 审计发现的禁用 motif 总命中数，应为 0 |
| `max_homopolymer` | 最长同聚物游程 |
| `pareto` | 是否位于最终束的三目标 Pareto 前沿 |
| `valid` | 独立审计是否通过 |
| `errors` | 审计未通过时的原因列表 |

JSON 报告的顶层 `schema` 为 `codonweave.report.v1`，并在 `constraints.motifs` 中列出本次生效
的全部 motif 名称和序列，便于复现实验。

## 6. 算法概述

1. 用内置的 *E. coli* W3110 密码子表计算每个同义密码子的相对适应度权重。
2. 把克隆位点、SD-like motif、同聚物和自定义 motif（及其反向互补）构造成 Aho-Corasick 自动机。
3. 按蛋白 N→C 方向逐位做束搜索。扩展一个密码子时，在新增的 3 个碱基上推进自动机；任何一次
   命中都会丢弃该扩展。GC 后缀上下界用于提前剪枝。
4. 束内分数综合当前平均对数适应度、邻近窗口局部重复率、GC 目标偏离；按
   `(自动机状态, GC 计数)` 分组保留候选，避免束坍缩。
5. 对最终束用完整序列重新计算 CAI、GC 和精确重复率，计算 Pareto 前沿，再按多样性阈值选取
   最多 `top_k` 条设计。
6. 用与搜索过程独立的审计函数复核所有设计，然后写出报告。

完整公式、复杂度分析和取舍见 [docs/ALGORITHM.md](docs/ALGORITHM.md)。

## 7. 命令行参数

| 参数 | 默认值 | 说明 |
| --- | --- | --- |
| `-i, --input` | 必填 | 蛋白 FASTA 或纯序列文件 |
| `-o, --output` | 必填 | 输出目录 |
| `--beam, --beam-width` | 64 | 每步保留的前缀数 |
| `--top, --top-k` | 5 | 最多返回的多样性设计数 |
| `--kmer` | 8 | 重复目标的 $k$ |
| `--gc-min` / `--gc-max` | 0.30 / 0.70 | GC 硬约束区间 |
| `--gc-target` | 0.50 | GC 软目标，必须位于区间内 |
| `--max-homopolymer` | 5 | 单碱基最大游程；0 表示关闭 |
| `--no-restriction-sites` | 关闭 | 不使用内置克隆位点集合 |
| `--no-sd` | 关闭 | 不使用内置 SD-like 模式 |
| `--forbid MOTIF` | 无 | 追加禁用 motif，可重复；U 会转为 T |
| `--repeat-window` | 48 | 局部重复的邻近上下文长度（nt） |
| `--repeat-weight` | 0.1 | 最终和束内重复项权重 |
| `--gc-weight` | 2.0 | GC 目标偏离权重 |
| `--diversity` | 0.005 | 设计间最小汉明距离占 DNA 长度的比例 |
| `--table` | 内置 W3110 | 自定义密码子表 CSV |
| `--csv` | 不导出 | 可选的汇总 CSV 路径 |

`--gc-min <= --gc-target <= --gc-max` 是必须满足的关系。若 GC 目标偏离区间，命令返回
退出码 2 并打印可操作的错误信息，不会生成报告。

## 8. 密码子表与自定义

内置表为 *E. coli* W3110 密码子使用表，来源为
[Kazusa Codon Usage Database](https://www.kazusa.or.jp/codon/cgi-bin/showcodon.cgi?species=316407&aa=1&style=N)：
4332 条 CDS、1,372,057 个密码子。原始表经整理后保存为
`src/codonweave/data/ecoli_w3110.csv`，字段为 `aa,codon,fraction`（同一氨基酸的 fraction 之和
为 1）。

若目标宿主不是大肠杆菌，可提供相同格式的 CSV：

```csv
aa,codon,fraction
M,ATG,1.0
L,CTG,0.50
L,TTG,0.20
L,CTT,0.15
L,CTA,0.08
L,TTA,0.07
...
```

要求：

- 覆盖标准遗传密码的 20 种氨基酸；
- 每行一个密码子，fraction 为正；
- 同一氨基酸的 fraction 会归一化为相对数，最高值对应权重 1；
- 密码子表只改变目标函数，不会自动改变 motif 集合或宿主生物学假设。

## 9. Python API

```python
from codonweave import OptimizationParameters, optimize_protein
from codonweave.constraints import build_constraint_set

constraints = build_constraint_set(
    max_homopolymer=5,
    extra_forbidden=["GGTCTC", "CGTCTC"],
)
result = optimize_protein(
    "MSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGKLTLK",
    constraints=constraints,
    gc_min=0.30,
    gc_max=0.70,
    gc_target=0.50,
    parameters=OptimizationParameters(beam_width=128, top_k=5),
)
for design in result.designs:
    print(design.rank, design.cai, design.gc, design.valid, design.sequence[:30])

report = result.to_dict()
```

`optimize_protein` 在不可行时抛出 `InfeasibleDesignError`，输入非法时抛出
`InvalidInputError`；两者都继承自 `CodonWeaveError`。若搜索宽度过小导致在某一步无可行前缀，
可以增大 `beam_width` 或放宽约束。

## 10. 应用效果：真实蛋白基准

`scripts/benchmark.py` 在 8 条蛋白上比较了三种策略：

- **CodonWeave**：默认参数、`beam_width=256`、最多 5 条设计；
- **naive**：每个氨基酸直接取内置表中权重最高的密码子，不做约束处理；
- **random**：每个位点在同义密码子中均匀随机抽样，每个蛋白抽 200 条，不做约束处理。

随机种子为 `20261229`。所有结果用同一个独立审计函数评估。完整数据见
[benchmark/summary.md](benchmark/summary.md) 与 [benchmark/results.json](benchmark/results.json)。

| 蛋白 | 长度/aa | CodonWeave CAI | GC | 8-mer 重复率 | 设计数 | 耗时/s | naive 是否通过 | random 有效比例 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| GFP (P42212) | 238 | 0.9940 | 0.4930 | 0.0552 | 5 | 0.41 | 否 | 0% |
| TEM-1 (P62593) | 286 | 0.9924 | 0.5781 | 0.0329 | 5 | 0.61 | 否 | 1% |
| 胰岛素原 (P01308) | 110 | 0.9602 | 0.6152 | 0.0650 | 5 | 0.22 | 否 | 1% |
| 硫氧还蛋白 (P0AA25) | 109 | 1.0000 | 0.5260 | 0.0156 | 5 | 0.19 | 是 | 22% |
| RecA (P0A7G6) | 353 | 0.9869 | 0.5477 | 0.0780 | 4 | 0.79 | 否 | 0% |
| GroEL (P0A6F5) | 548 | 0.9835 | 0.5773 | 0.1497 | 2 | 2.32 | 否 | 0% |
| 人血清白蛋白 (P02768) | 609 | 0.9844 | 0.5249 | 0.1330 | 2 | 2.50 | 否 | 0% |
| β-半乳糖苷酶 (P00722) | 1024 | 0.9915 | 0.5872 | 0.1511 | 1 | 4.58 | 否 | 0% |

主要观察：

- 在 8 条蛋白上，CodonWeave 的 top 设计全部通过硬约束审计；naive 只有 1 条通过。
- CodonWeave 的 top 设计 CAI 为 0.9602–1.0000，同时把 GC 保持在目标区间内。
- 约束无关的随机抽样通过率只有 0–22%；这说明 GFP 等序列中的 NdeI（`CATATG`）、SD-like
  片段、poly-T/poly-A 并不是罕见事件，不能仅靠随机抽样后筛选。
- 设计数随蛋白变长而减少，这是多样性阈值的预期行为：长序列更难找到与已选设计有足够汉明距离
  的候选。报告仍会给出实际找到的设计数。

> 这些是比较序列指标和约束通过率的计算实验，不是湿实验表达量数据。CAI 或重复率更低并不
> 等价于更高的蛋白产量。

### 权重调节的观察

在 GFP、TEM-1 和 GroEL 上单独改变 `--repeat-weight`（`beam=256`、`top_k=1`）：

- GFP：`0 → 0.5` 时 CAI 从 0.9940 降到 0.9914，8-mer 重复率从 0.0552 降到 0.0382；
- TEM-1：CAI 从 0.9924 降到 0.9908，重复率从 0.0341 降到 0.0270；
- GroEL：CAI 从 0.9853 降到 0.9832，重复率从 0.1643 降到 0.1491。

变化方向符合预期：减小重复项权重可以保留更多 CAI，但会容忍更多重复；具体数值取决于蛋白和
束宽。GC 目标默认是软目标，`--gc-weight` 较小时其拉动有限；需要更强的 GC 控制时应提高
`--gc-weight`，同时注意 CAI 通常会下降。GC 上下界仍是硬约束。

完整网格结果见 [benchmark/sensitivity.md](benchmark/sensitivity.md) 与
[benchmark/sensitivity.json](benchmark/sensitivity.json)，可用
`python scripts/sensitivity.py --output benchmark` 复现。

## 11. 测试

```powershell
python -m unittest discover -s tests -v
```

当前测试覆盖密码子表、CAI 计算、Aho-Corasick 重叠匹配和跨密码子匹配、同聚物与反向互补位点、
输入校验、优化器约束、确定性、多样性、不可行 GC、FASTA/纯文本解析、CLI 正常与错误路径。
测试使用项目内的临时目录（`tests/_tmp`），运行结束时自动清理。

## 12. 项目结构

```text
CodonWeave/
├─ src/codonweave/
│  ├─ __init__.py          公共 API
│  ├─ __main__.py          模块入口
│  ├─ cli.py               命令行
│  ├─ codon_table.py       密码子表与 CAI
│  ├─ constraints.py       Aho-Corasick、内置 motif 集合
│  ├─ optimizer.py         束搜索、打分、Pareto、多样性
│  ├─ validation.py        独立审计与 k-mer 指标
│  ├─ io.py                FASTA/CSV 读写
│  └─ data/ecoli_w3110.csv 内置密码子表
├─ tests/test_codonweave.py
├─ scripts/benchmark.py    基准脚本
├─ scripts/sensitivity.py  权重敏感性实验
├─ benchmark/              基准结果
├─ examples/               示例蛋白与示例输出
├─ docs/                   算法说明和 logo
├─ pyproject.toml
├─ LICENSE
└─ README.md
```

## 13. 复现基准

```powershell
python scripts/benchmark.py --output benchmark
```

脚本使用当前环境中的 `codonweave` 包（无需安装时可通过 `PYTHONPATH` 指向 `src`）；输出
`results.json`、`results.csv` 和 `summary.md`。若需要与本文表格比较，请保持 `beam=256`、
`top_k=5`、`random=200` 和相同随机种子（脚本默认值）。

## 14. 局限与后续工作

- **不预测翻译效率**：CAI 是密码子偏好的代理，不能替代核糖体碰撞、mRNA 降解、tRNA 丰度
  动态和宿主生理状态等因素。重复率也不是 RNA 最小自由能，CodonWeave 没有做 mRNA 二级结构
  预测。
- **未覆盖全部酶库**：内置是 20 条常见克隆位点相关 motif；用户需要自行传入 `--forbid`，
  或在使用前核对目标克隆方案的全套限制性内切酶和载体序列。
- **无确定性全局最优保证**：束搜索是启发式搜索；`beam_width` 越大质量越高，但不能保证找到
  全局最优。不可行判断针对所选束宽，而不是所有可能设计。
- **未进行湿实验验证**：当前“应用效果”来自对真实蛋白序列的计算基准和约束审计。
- **算法复杂度**：当前实现为纯 Python 字符串搜索，对超长蛋白（数千 aa）和高束宽的速度不如
  编译型实现；可通过局部化的并行或原生扩展优化。
- **遗传密码**：当前聚焦标准遗传密码和大肠杆菌表达；非标准密码子宿主需要扩展表、翻译逻辑
  和 motif 集合。

可能的后续方向包括：从 GenBank 直接读取 CDS 并构建宿主特异性密码子表；支持多蛋白融合构建
表达盒；加入 mRNA 折叠预测和密码子配对（codon pair）指标；提供可视化报告和更多酶的约束库。

## 15. 引用与致谢

如果课程报告或后续工作使用了本工具，可引用为：

> CodonWeave Contributors. CodonWeave: 约束感知的多目标大肠杆菌密码子优化工具
> （版本 0.1.0）[CP/OL]. 2026.

密码子使用表来自 Kazusa Codon Usage Database；蛋白序列来自 UniProt（示例 FASTA 的标题中保留
了登录号）。内置禁用 motif 集合参考了常见克隆载体与 Shine-Dalgarno 序列的文献知识。基准蛋白
的选取仅用于覆盖不同长度和不同 GC 难度的场景，不代表对某一表达系统的偏好。

## 16. 许可

本项目使用 [MIT License](LICENSE) 发布。您可以自由使用、修改和再分发，但请保留版权与许可声明。
