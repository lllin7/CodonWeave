# CodonWeave 算法说明

本文档说明 CodonWeave 的数学模型、约束处理方式和搜索策略。对应的实现位于
`src/codonweave/optimizer.py`、`src/codonweave/constraints.py` 与
`src/codonweave/codon_table.py`。

## 1. 问题定义

给定一条长度为 $L$ 的氨基酸序列 $A=a_1a_2\cdots a_L$，每个残基 $a_i$ 对应一个同义密码子集合
$S(a_i)$。密码子优化要选择一个序列 $c_1c_2\cdots c_L$（$c_i\in S(a_i)$），在满足若干硬约束的同时
使多个目标尽可能好。

CodonWeave 处理三个目标：

1. **密码子适应指数（CAI）**：越大表示越接近宿主的高频密码子；
2. **GC 含量**：希望落在用户给定区间内，并尽可能接近目标值 $g^*$；
3. **低复杂度重复**：以固定长度的 $k$-mer 重复率度量，越低越靠近低复杂度序列风险越小。

硬约束包括禁止的克隆位点、SD-like 序列、同聚物、可选的用户自定义 motif，以及 GC 含量的上下界。
硬约束在搜索过程中逐位检查，最终设计会由一个与优化器独立的函数重新审计。

## 2. 密码子适应指数

对每个同义密码子 $c$，令 $n(c)$ 为它在参考编码序列集合中的出现次数，

$$
w(c)=\frac{n(c)}{\max_{c'\in S(a)} n(c')} \quad (0<w(c)\le 1).
$$

对候选编码序列 $c_1\cdots c_L$，CAI 定义为

$$
\mathrm{CAI}=(w(c_1)w(c_2)\cdots w(c_L))^{1/L}=\exp\left(\frac{1}{L}\sum_{i=1}^{L}\ln w(c_i)\right).
$$

实现中直接使用 $\ln w(c_i)$ 的和。内置表来自 Kazusa 的 *Escherichia coli* W3110 密码子使用表
（4332 条 CDS，1,372,057 个密码子）。最高频密码子的权重为 1，因此 CAI 的理论最大值为 1。
不同基因的 CAI 绝对值不宜直接与文献中的其他宿主参考集比较；需要时可替换 CSV 中的同义密码子频数。

## 3. 硬约束的在线检测

### 3.1 Aho-Corasick 自动机

把全部禁止 motif 及其反向互补序列插入一个 Aho-Corasick 自动机。自动机的每个节点保存
`next`、`fail`、`out` 和 `depth`。当按 5'→3' 方向逐位加入碱基时：

```python
state = automaton.step(state, base)
for hit in automaton.nodes[state].out:
    ...
```

- **反向互补**：禁止 motif 在任意一条链上出现都不可接受，因此两个方向都加入自动机。
- **相邻密码子**：密码子是连续拼接的，motif 可能跨越两个甚至三个密码子的边界。自动机状态在
  密码子之间持续保留，所以跨边界匹配不会被遗漏。
- **长度覆盖**：自动机支持任意长度的 motif。每加入一个密码子，`transition_codon` 会在 3 个
  碱基上依次推进自动机，并在任意一次输出命中时返回失败状态。前缀中更早的匹配已经在前面的
  步骤中检查过，因此不需要在拼接完成后重新扫描。

Aho-Corasick 的转移是 $O(1)$（已预计算完整 goto/fail 转移），检查复杂度与 motif 总长度无关。

### 3.2 同聚物和自定义 motif

默认参数 `--max-homopolymer 5` 表示允许最多 5 个连续相同碱基，即禁止 6 连。该约束与禁用
motif 一样被编码进自动机：`homopolymer_motifs(max_homopolymer)` 会为每种碱基生成一条
长度 `max_homopolymer+1` 的 motif。将该参数设为 0 可以关闭这类约束。

用户可以在 CSV 或 `--forbid` 中追加 motif，长度不受 6 nt 限制。对于每条禁止 motif，自动机
同时加入其反向互补。内置集合为 20 个常见克隆位点（含两对 Type IIS 位点的反向互补）加 3 个
SD-like 模式：

- `GGAGG`、`AGGAG`、`GGGAG`（原核 SD 序列样片段）。

### 3.3 已有位点的严格处理

优化器不会在末尾对生成序列做“找位点—替换—重新检查”的修补。每次尝试一个密码子时，若在新增
的 3 个碱基上触发任何禁止 motif，或同聚物超限，该密码子立即被丢弃。这样，继续向后延伸不可能
“修复”已经形成的禁止 motif，搜索空间可以被安全地提前剪枝。最终报告前还会调用独立的
`audit_design`，对整条序列重新扫描全部 motif、同聚物、GC 和翻译结果。

## 4. GC 约束与可行性剪枝

设密码子 $c$ 的第 $j$ 位为 $c[j]$，其 GC 贡献为

$$
g(c)=\mathbf{1}[c[0]\in\{\mathrm G,\mathrm C\}]+\mathbf{1}[c[1]\in\{\mathrm G,\mathrm C\}]
+\mathbf{1}[c[2]\in\{\mathrm G,\mathrm C\}].
$$

编码序列的 GC 含量为 $\sum_i g(c_i)/(3L)$。

在搜索开始前，先为每个位置 $i$ 计算剩余区间 $[i,L)$ 上可实现的最小和最大 GC 碱基数：

$$
\mathrm{minGC}_i=\sum_{j=i}^{L-1}\min_{c\in S(a_j)}g(c),\qquad
\mathrm{maxGC}_i=\sum_{j=i}^{L-1}\max_{c\in S(a_j)}g(c).
$$

若已经使用 $G_{\mathrm{used}}$ 个 GC 碱基，下一步剩余可实现范围为
$[G_{\mathrm{used}}+\mathrm{minGC}_i,\ G_{\mathrm{used}}+\mathrm{maxGC}_i]$。若该范围与
$[\lceil 3Lg_{\min}\rceil,\ \lfloor 3Lg_{\max}\rfloor]$ 不相交，就不必继续搜索。这个界是保守的
（忽略了 motif 的额外限制），因此不会误删可行解，但能剪掉许多在 GC 上已经不可能的路径。

## 5. 束搜索

每个束元素保存：

- `seq`：已拼出的编码序列；
- `log_sum`：各密码子 $\ln w(c_i)$ 的累计和；
- `gc`：累计 GC 碱基数；
- `tail`：末尾最多 `repeat_window + kmer - 1` nt，用于局部重复的增量计算；
- `ac_state`：Aho-Corasick 当前状态；
- `local_repeats`：局部重复窗口内累计的新增重复计数；
- `score`：当前束内打分。

对位置 $i$，对束中每个前缀枚举 $S(a_i)$ 的所有密码子，依次做：

1. 用 `automaton.transition_codon` 连续推进 3 个碱基，检查禁止 motif 和同聚物；任何一次输出
   命中都会返回 `-1`，该密码子被丢弃；
2. 计算新的 GC 计数，并用 §4 的界判断剩余位置能否达到要求；
3. 从 `tail + codon` 计算新产生的 3 个 $k$-mer 是否在邻近窗口中重复出现，累加
   `local_repeats`；
4. 更新 `tail` 为拼接序列末尾的 `repeat_window + kmer - 1` nt，计算束内打分。

通过所有检查的扩展进入候选池，每个位置最多保留 `beam_width` 个候选。

### 5.1 束内打分

对长度为 $p$ 的前缀，束内打分为

$$
\mathrm{score}_{\mathrm{beam}}
=\frac{\sum_{j=1}^{p}\ln w(c_j)}{p}
-\lambda_{\mathrm{rep}}\frac{N_{\mathrm{local}}}{|K|}
-\lambda_{\mathrm{gc}}\left(\frac{G_{\mathrm{used}}}{3p}-g^*\right)^2.
$$

其中 $N_{\mathrm{local}}$ 是当前前缀累计的“在邻近窗口内再次出现的 $k$-mer”计数，
$|K|$ 取最终完整序列的窗口总数 $\max(1,3L-k+1)$。对于新密码子末尾的每个碱基，`
_local_repeat_increment` 取以该碱基结尾的 $k$-mer，并检查它是否出现在此前
`repeat_window` nt 的上下文中。这样前缀之间的比较在每一步都使用相同的分母，且计算只依赖
长度固定的 `tail`。重复项和 GC 项均有界，因此它们不会淹没对数 CAI 项。

### 5.2 按（自动机状态，GC 进度）分组的保活

如果只按总分取前 `beam_width` 个前缀，早期看起来稍差、但状态不同的前缀可能被全部淘汰，导致束在
后期缺少可行的“避让”空间。CodonWeave 先按 `(ac_state, gc)` 分组，每组保留当前分数最高的若干
候选，组内上限为

$$
\max(2,\ \lfloor \text{beam\_width}/16\rfloor).
$$

这个分组是启发式保活策略，并非严格的支配关系：同一个 `(state, gc)` 的两个前缀在自动机和 GC
上具有相同的后续可行性信息，但它们的局部重复历史和全文 $k$-mer 分布可能不同。因此不能保证
删除的前缀永远不可能更优，但可以显著降低束坍缩为单一编码风格的概率。剩余名额再按分数从高
到低补齐，总数不超过 `beam_width`。

### 5.3 无可行解

如果某一位置的所有扩展都被约束或 GC 界拒绝，或者 GC 上下界本身不可能，算法抛出
`OptimizationError`，并给出可操作的建议（例如放宽 GC 区间、增加合成手段或调整 motif 集合）。
它不会返回一条“尽量接近约束”的序列，避免把不可靠结果交给下游实验。

## 6. 最终打分与 Pareto 前沿

搜索结束后，对束中的前缀用完整长度计算

$$
\mathrm{score}_{\mathrm{final}}
=\frac{\sum_{i=1}^{L}\ln w(c_i)}{L}
-\lambda_{\mathrm{rep}}\frac{N_{\mathrm{dup}}}{L-k+1}
-\lambda_{\mathrm{gc}}\left(\frac{G_{\mathrm{total}}}{3L}-g^*\right)^2,
$$

其中 $N_{\mathrm{dup}}$ 是重复 $k$-mer 窗口数。注意束内用当前可见窗口比较，最终用全序列窗口
重新计算，因此束内最高分不必等于最终最高分。

然后在束内的有效设计上计算帕累托前沿。目标向量为

$$
(\mathrm{CAI},\ -|GC-g^*|\cdot \mathbf{1}[\lambda_{\mathrm{gc}}>0],\
-\text{重复率}\cdot \mathbf{1}[\lambda_{\mathrm{rep}}>0]).
$$

设计 $x$ 支配设计 $y$，当且仅当 $x$ 的三个目标都不差且至少一个严格更好。被其他设计支配的设计
标记为 `pareto=false`；未被支配的组成 Pareto 前沿。`pareto_front_size` 返回该前沿的大小。
将某个权重设为 0 时，对应目标从帕累托比较中退出，避免把一个“未启用”的目标误当成仍然生效。

## 7. 多样性选择

最终候选按最终分数降序排列。为了避免多个设计只是少数密码子的微小变体，选择时要求候选与已选
设计的汉明距离至少为

$$
d_{\min}=\left\lceil \text{diversity}\times 3L \right\rceil.
$$

默认 `diversity=0.005`，即约 0.5% 的 DNA 长度（例如 609 aa 的 HSA 对应 1827 nt，
实际阈值为 10 nt）。
达到 `top_k` 后停止。若满足距离条件的候选不足，则输出较少的设计。这个“最多 `top_k`”的行为
已经在 API 和 CLI 帮助中说明。

## 8. 复杂度

设蛋白长度为 $L$，每步平均候选密码子数为 $\bar s$（最多 6），束宽为 $B$，局部重复窗口为
$R$，禁止模式总长为 $M$。

- 自动机构建：$O(M)$；
- 每个前缀扩展：枚举密码子、自动机转移均为均摊 $O(1)$；局部重复检查在长度至多
  $R+k-1$ 的 `tail` 上做字符串匹配，复杂度 $O(R)$，因此单步约为
  $O(B\cdot\bar s\cdot R)$；
- 总时间近似 $O(B\cdot L\cdot\bar s\cdot(R+k))$，实际还包含 Python 字符串拼接；在当前实现
  中，8 条基准蛋白的耗时从 109 aa 的 0.19 s 增长到 1024 aa 的 4.58 s；
- 空间：自动机 $O(M)$，束 $O(BL)$（每个元素保存完整前缀字符串和长度 $O(R+k)$ 的 `tail`）。

对于超过 1000 aa 的蛋白，建议先用较大 `beam_width` 运行几十秒级的探索性任务，或在调用方
分片段设计后再做整体审计；工具不会替代实验验证。

## 9. 设计取舍

1. **纯标准库**：不引入 numpy、biopython 等依赖，降低课程环境和离线集群的安装成本。代价是
   长序列和高束宽时的速度不是最优；当前实现优先保证结果可复现、代码可审计。
2. **禁止位点用手工集合而非全部限制性内切酶**：常见克隆位点和 SD-like 模式是最容易造成实验
   返工的约束。用户可通过 `--forbid` 追加任意长度的 motif；更长或更全的酶库可以作为后续
   工作。
3. **重复率而不是 RNA 最小自由能**：RNA 二级结构预测需要额外的热力学模型，而且与宿主、生长条件
   强相关。本工具把低复杂度重复作为可解释的代理指标，不宣称能预测翻译效率。
4. **多目标而非单目标**：只有 CAI 最大化的设计往往带有较多低复杂度重复；Pareto 前沿和
   `top_k` 多种设计让实验者可以在速度、GC 和序列多样性之间做选择。

## 10. 复现

```powershell
python -m pip install -e .
python -m unittest discover -s tests -v
python scripts/benchmark.py --output benchmark
```

`benchmark/results.json` 保存每个蛋白的 CodonWeave 设计、naive 设计、随机抽样统计与约束审计
结果；`benchmark/results.csv` 与 `benchmark/summary.md` 是便于阅读的汇总。
