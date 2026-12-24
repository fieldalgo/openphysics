# Fixed

## English

- `simcase` Studio: **a first-order structure whose force or work check fails is corrected once before it is refused.** It is solved again with galerkin's correction against its element stresses' residual (new `correction=True` of `solve_elasticity_3d`, `solve_thermoelasticity_3d` and `ThermoelasticOperator3D`, which ten-node elements always take), every value taken from the corrected solution, and checked again at the same 1e-9. A cantilever 50 x 10 x 1 mm at Poisson's ratio 0.49 was refused at h 0.5 and 0.4 mm (work 1.35e-9 and 1.93e-9) and now passes at about 1e-15. A solution that passes is not solved again, so other records keep their bits. [Version 16 section 15.5](docs/packages/simcase/cad_document_v16.md#155-results).

## 한국어

- `simcase` Studio: **힘이나 일의 검사에 실패한 1차 구조는 거부하기 전에 한 번 보정합니다.** 요소 응력의 잔차에 대한 galerkin의 보정으로 다시 풀고(`solve_elasticity_3d`, `solve_thermoelasticity_3d`, `ThermoelasticOperator3D`의 새 `correction=True`, 10절점 요소는 늘 이렇게 합니다), 모든 값을 보정한 해에서 가져와 같은 1e-9로 다시 검사합니다. 푸아송 비 0.49인 50 x 10 x 1 mm 외팔보는 h 0.5와 0.4 mm에서 거부되었는데(일 1.35e-9와 1.93e-9), 이제 약 1e-15로 통과합니다. 통과한 해는 다시 풀지 않으므로 다른 기록은 비트가 그대로입니다. [버전 16 15.5절](packages/simcase/cad_document_v16.md#155-결과).
