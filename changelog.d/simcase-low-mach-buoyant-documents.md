# Added

## English

- `simcase`: **`thermal.low_mach_buoyant2d` solves natural convection of a gas with large temperature differences from a document.** The density is that of an ideal gas at every point, and the run gives the absolute pressure a sealed enclosure reaches. The viscosity is a constant, a physmat table or Sutherland's law. The published cavity at Ra 1e6 with walls at 960 and 240 K is met within 1e-4 in the heat rate and the pressure. Every run says how much heat radiation could carry, which it leaves out. Example `low_mach_hot_wall_gap`. [Gas with large temperature differences](docs/packages/simcase/low_mach_buoyant_flow.md).
- `simcase`: `W-NON-BOUSSINESQ` of the buoyant kinds names that kind for a gas between closed walls, and otherwise says that it takes gases in closed parts only.
- `galerkin`: `low_mach_buoyant_flow` warns when the temperature leaves the range of its data by more than 1 % with no source to allow it, as `buoyant_flow` does. A coarse mesh without SUPG gave 287 K between walls at 500 and 300 K and said nothing. No result changes.
- `physmat`: `mass_per_depth` (kg/m), a result; `thermodynamic_pressure` in documents; `prandtl_number` and `sutherland_temperature` as material data.

## 한국어

- `simcase`: **`thermal.low_mach_buoyant2d`가 온도 차이가 큰 기체의 자연 대류를 문서로 풉니다.** 밀도는 모든 점에서 이상기체의 밀도이며, 밀봉된 공간이 이르는 절대 압력을 알려 줍니다. 점성은 상수, physmat 표, Sutherland 법칙 가운데 하나입니다. 960 K와 240 K 벽의 발표된 공동(Ra 1e6)을 열 유량과 압력 모두 1e-4 안으로 맞춥니다. 실행마다 결과에 없는 복사가 나를 수 있는 열을 알립니다. 예제 `low_mach_hot_wall_gap`. [온도 차이가 큰 기체](packages/simcase/low_mach_buoyant_flow.md).
- `simcase`: 부력 종류의 `W-NON-BOUSSINESQ`가 닫힌 벽 사이의 기체에는 그 종류를 알리고, 그 밖에는 닫힌 부분의 기체만 받는다고 알립니다.
- `galerkin`: `low_mach_buoyant_flow`가 `buoyant_flow`처럼, 온도가 그럴 열원 없이 자료의 범위를 1 % 넘게 벗어나면 경고합니다. SUPG 없는 거친 메시에서 500 K와 300 K 벽 사이에 287 K가 나와도 말이 없었습니다. 결과는 바뀌지 않습니다.
- `physmat`: 결과 물리량 `mass_per_depth`(kg/m), 문서의 `thermodynamic_pressure`, 재료 자료로서의 `prandtl_number`와 `sutherland_temperature`.
