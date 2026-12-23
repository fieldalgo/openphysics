# refsol.anisotropic_elasticity — 이방성 고체의 닫힌 3D 장

[English](../../../../../packages/galerkin-refsol/anisotropic_elasticity.md) | **한국어**

[galerkin-refsol 개요](overview.md)

직교 이방·일반 이방 3D 탄성 풀이를 채점하는 엄밀한 장입니다. 엔진을 불러오지 않습니다. 성분 순서는 xx, yy, zz, yz,
xz, xy이고 전단은 공학 전단입니다. 모든 계산이 4계 텐서 c_ijkl을 거치므로, 풀이의 여섯 성분 계산을 다른 길로
확인합니다.

| 함수 | 결과 |
|---|---|
| `elasticity_tensor(youngs_modulus=(E1, E2, E3), poisson_ratio=(ν12, ν13, ν23), shear_modulus=(G12, G13, G23), orientation=R)` | 유연도의 역을 R로 돌린 (6, 6) Pa. R의 열은 재료 축의 전체 좌표 성분 |
| `uniaxial_tension(points, elasticity_tensor, direction, stress)` | 단위 벡터 방향의 (장, 겉보기 영률) |
| `pure_bending(points, elasticity_tensor, stress=(s_x, s_y), length)` | σ_zz = (s_x x + s_y y)/length만 있는 상태. 어떤 강성에서도 변위가 2차식 |
| `stroh_exponential(points, elasticity_tensor, length, displacement)` | Stroh의 세 근에 대한 Re Σ A_m exp((x + p_m y)/length). 체적력이 없고 세 변위 성분이 모두 있음 |
| `orthotropic_tube(points, elasticity_tensor, radius=(a, b), gauge_pressure=(p_in, p_out))` | 평면 변형률, 재료 축 (r, θ, z): u_r = A r^k + B r^−k, k = √(C22/C11) |

장은 `AnisotropicField3D`이고 `displacement` (N, 3)과 (N, 3, 3)의 `displacement_gradient`, `strain`, `stress`를 가집니다.

**검사**(`tests/refsol/test_anisotropic_elasticity_reference.py`): 규소의 [100], [110], [111] 영률과 비축 영률 공식,
중심 차분으로 구한 응력의 발산과 변위 기울기, 굽힘 응력, 반지름 방향 식을 따로 수치로 푼 관(1e-8), 등방 텐서에서
`refsol.elasticity3d.thick_cylinder`와의 비교입니다.
