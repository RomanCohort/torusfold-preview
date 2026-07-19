"""
TorusFold-Scheme2 — circRNA 3D 结构预测（零训练几何求解 + OpenMM 粗粒度精修）。

核心模块:
- GeometricConstraintSolver: 正多边形初始化 + 配对约束满足 + Shapiro-Barnes 闭合校正
- openmm_refine: OpenMM 粗粒度能量最小化 (每核苷酸 1 粒子)
- predict_3d: 端到端序列 → 3D 坐标

典型用法::

    from torusfold_scheme2 import predict_3d
    result = predict_3d("AUGCAUGC...", platform_name="CPU")
    coords = result["coords"]   # (N, 3) Ang
"""
from .constraint_solver import (
    GeometricConstraintSolver,
    SolverConfig,
    circular_distance_matrix_np,
    is_bsj_crossing_np,
)
from .refine import (
    vienna_pair_probs,
    scheme2_initial_coords,
    openmm_refine,
    predict_3d,
    BOND_LEN,
    PAIR_DIST,
    CLASH_DIST,
)

__all__ = [
    "GeometricConstraintSolver",
    "SolverConfig",
    "circular_distance_matrix_np",
    "is_bsj_crossing_np",
    "vienna_pair_probs",
    "scheme2_initial_coords",
    "openmm_refine",
    "predict_3d",
    "BOND_LEN",
    "PAIR_DIST",
    "CLASH_DIST",
]

__version__ = "0.1.0"
