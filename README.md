# TorusFold-Scheme2

circRNA 3D 结构预测：**零训练几何约束求解 + OpenMM 粗粒度精修**（Scheme 2）。

> 不依赖任何训练数据，纯几何 + 物理力场，适用于长序列（>150 nt）环形 RNA 的批量 3D 坐标生成。

## 算法概览

Scheme 2 由两阶段组成：

**阶段 1 — 几何约束求解（`constraint_solver.py`）**
- 正多边形初始化（构造上保证闭合，BSJ 首尾自然对接）
- 迭代扰动满足 Watson-Crick 配对距离约束（C1'-C1' ≈ 10.6 Å）
- Shapiro-Barnes 闭合校正
- 模拟退火 BSJ 闭合（IsRNAcirc-inspired）
- 粗粒度能量排序

**阶段 2 — OpenMM 粗粒度精修（`refine.py`）**
- 每核苷酸 1 个粒子（P 原子代表）
- `HarmonicBondForce`：相邻 P-P 键 (5.9 Å) + BSJ 首尾键 → 强制闭合
- `CustomBondForce`：ViennaRNA 配对距离约束
- `CustomNonbondedForce`：软排斥（消位阻）+ 弱吸引（促折叠）
- L-BFGS 能量最小化；中等序列（401–1000 nt）加 MD 退火跳出局部解

物理参数全部来自 RNA 几何：骨架键长 5.9 Å、WC 配对 10.6 Å、最小非键距离 3.0 Å、A-form 二面角偏好。

## 安装

```bash
git clone https://github.com/RomanCohort/torusfold-preview.git
cd torusfold-preview

# 核心包（纯 numpy）
pip install -e .

# 精修所需依赖（推荐 conda）
conda install -c conda-forge openmm
conda install -c bioconda viennarna
```

## 快速开始

```python
from torusfold_scheme2 import predict_3d

result = predict_3d("AUGCAUGCAUGCAUGC" * 20, platform_name="CPU")
coords = result["coords"]   # (N, 3) Å，P 原子粗粒坐标
print(f"BSJ 闭合距离: {result['bsj_after']:.2f} Å (理想 ~5.9)")
```

单条命令行：

```bash
python examples/predict_single.py --fasta seq.fasta --output coords.npy
```

## 分阶段使用

```python
from torusfold_scheme2 import vienna_pair_probs, scheme2_initial_coords, openmm_refine

# 1. ViennaRNA 配对概率
pairs, bpp = vienna_pair_probs(sequence, threshold=0.3)

# 2. 几何求解初始坐标
init = scheme2_initial_coords(sequence, pairs, n_samples=8)

# 3. OpenMM 精修
refined, e0, e1 = openmm_refine(init, pairs, platform_name="CPU")
```

## 局限

- 每核苷酸 1 粒子的粗粒度模型，不输出全原子结构
- 短序列（≤150 nt）建议用 [isRNAcirc](https://github.com/SunLab-bioinf/isRNAcirc)，本方案面向长序列
- OpenCL 多 worker 在单核显机器上会严重退化（JIT 编译并发冲突），生产建议用 CPU 多进程

## 许可

MITNC-1.0，见 [LICENSE](LICENSE)。

## 引用

> 论文待发表，引用信息会在发表后补到这里。
