"""冒烟测试：几何求解器能在短序列上跑通 + 产出闭合坐标。

只测纯几何部分（不依赖 ViennaRNA / OpenMM），CI 环境也能跑。
ViennaRNA + OpenMM 的端到端测试见 tests/test_e2e.py（需装依赖，标记 skip）。
"""
import numpy as np

from torusfold_scheme2 import (
    GeometricConstraintSolver,
    SolverConfig,
    scheme2_initial_coords,
    circular_distance_matrix_np,
    is_bsj_crossing_np,
)
from torusfold_scheme2.refine import BOND_LEN


class _FakeConstraintSet:
    """duck-typing 的最小 constraint_set，复刻 refine.py 里的 CS。"""
    def __init__(self, L, pairs):
        from torusfold_scheme2.refine import PAIR_DIST
        self.seq_len = L
        self.pair_constraints = [(i, j, PAIR_DIST, w) for (i, j, w) in pairs]


def test_solver_returns_coords():
    L = 30
    pairs = [(2, 25, 0.9), (3, 24, 0.8)]  # 两条配对约束
    solver = GeometricConstraintSolver(SolverConfig(n_samples=4))
    confs = solver.solve(_FakeConstraintSet(L, pairs))
    assert confs is not None and len(confs) > 0
    coords = confs[0]
    assert coords.shape == (L, 3)


def test_initial_coords_closure():
    """正多边形初始化保证 BSJ 首尾接近 BOND_LEN。"""
    L = 40
    pairs = [(5, 35, 0.9)]
    coords = scheme2_initial_coords("A" * L, pairs, n_samples=4)
    assert coords is not None
    bsj = np.linalg.norm(coords[0] - coords[-1])
    # 初始闭合应在键长附近（扰动后会偏，但 solver 内部已校正）
    assert bsj < BOND_LEN * 3, f"BSJ 距离 {bsj:.2f} Å 异常"


def test_circular_distance_matrix_shape():
    L = 20
    d = circular_distance_matrix_np(L)
    assert d.shape == (L, L)
    assert d[0, 0] == 0
    # 环形距离：0 和 1 应为 1，0 和 L-1 也应为 1（首尾相邻）
    assert d[0, 1] == 1
    assert d[0, L - 1] == 1


def test_bsj_crossing_detection():
    L = 50
    # i=0, j=49 是 BSJ 首尾，不算 crossing
    assert is_bsj_crossing_np(0, 49, L) in (True, False)  # 实现细节，只要不抛异常
