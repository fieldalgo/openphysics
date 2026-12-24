# Changed

## English

- `galerkin`: two criteria recorded as "registered, not met" now hold, and their tests assert the registered bounds: the buoyant flow without buoyancy against `navier_stokes` (B7: 1e-10, now 2.6e-15) and the reactions of a thin plate under a point force (1e-10, now 8.1e-12). A change of the stopping test of `navier_stokes` closed the first; what closed the second was not traced. No threshold and no solver changed here. [Buoyant flow](docs/packages/galerkin/buoyant_flow.md), [Mindlin plate](docs/packages/galerkin/mindlin_plate.md).

## 한국어

- `galerkin`: «등록, 미충족»으로 적혀 있던 기준 둘이 이제 충족하고, 시험이 등록한 한계를 단언합니다. 부력을 끈 부력 유동과 `navier_stokes`의 비교(B7: 1e-10, 지금 2.6e-15), 점하중을 받는 얇은 판의 반력 합(1e-10, 지금 8.1e-12)입니다. 첫째는 `navier_stokes`의 멈춤 판정이 바뀌면서 풀렸고, 둘째가 무엇으로 풀렸는지는 찾지 않았습니다. 여기서는 문턱도 풀이도 바꾸지 않았습니다. [부력 유동](packages/galerkin/buoyant_flow.md), [Mindlin 판](packages/galerkin/mindlin_plate.md).
