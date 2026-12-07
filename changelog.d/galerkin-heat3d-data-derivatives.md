# Added

## English

- `galerkin`: **steady 3D heat conduction differentiates with respect to its data in JAX and PyTorch.** `solve_steady_heat_3d` takes JAX or PyTorch values for the conductivity (scalar or region table), the heat source (scalar, region table, (T,) array or a centroid callback returning live values), the prescribed temperatures, the inward flux and both members of each convection pair, as the 2D solver does. The NumPy solve gives the numbers and every check; one more solve in that library carries the derivative through the adjoint. Every field equals the NumPy solve within 1e-12, the derivatives equal slab closed forms within 1e-10, central differences within 1e-7, and the direct sensitivity method within 1e-12. The derivative solve factors the full system at every size: on a 103,823-node box a gradient took about 5 minutes and 8 GB. Live values with radiation, natural convection, thermal contact or a motion are refused with the reason. [3D steady heat](docs/packages/galerkin/differentiation.md#3d-steady-heat).

## 한국어

- `galerkin`: **3D 정상 열전도가 JAX와 PyTorch에서 자료에 대해 미분됩니다.** `solve_steady_heat_3d`는 2D 풀이기처럼 전도도(스칼라 또는 영역표), 열원(스칼라, 영역표, (T,) 배열, 또는 살아 있는 값을 돌려주는 중심점 콜백), 지정 온도, 들어오는 열유속, 각 대류 쌍의 두 값을 JAX나 PyTorch 값으로 받습니다. NumPy 풀이가 수와 모든 검사를 주고, 그 라이브러리로 한 번 더 푸는 풀이가 수반을 통해 미분을 나릅니다. 모든 필드가 NumPy 풀이와 1e-12 안에서 같고, 미분은 슬래브 닫힌 꼴과 1e-10, 중앙 차분과 1e-7, 직접 민감도법과 1e-12 안에서 같습니다. 미분 풀이는 크기와 상관없이 계 전체를 분해하므로 절점 103,823개 상자에서 gradient에 약 5분과 8 GB가 들었습니다. 살아 있는 값을 복사, 자연 대류, 열 접촉, motion과 함께 주면 이유와 함께 거부합니다. [3D 정상 열](packages/galerkin/differentiation.md#3d-정상-열).
