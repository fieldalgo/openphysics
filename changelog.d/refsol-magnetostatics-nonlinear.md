# Added

## English

- `galerkin-refsol`: **`refsol.magnetostatics_nonlinear`, closed-form references for 2D magnetostatics with a nonlinear B-H curve.** The Froehlich curve `B = mu0 H + H/(alpha + beta |H|)` with closed-form H(B), energy and coenergy densities (`froehlich_curve`), and three geometries where Ampère fixes H: a slab with a nonlinear layer, a coax with a nonlinear ring and a long solenoid with a nonlinear core, each with fields, energy, coenergy and flux linkage. Derived without the solver; self-checked by quadrature, `W + W' = integral B.H`, `dW'/dI = Lambda` and the linear limits of `refsol.magnetostatics`. [refsol.magnetostatics_nonlinear](docs/packages/galerkin-refsol/magnetostatics_nonlinear.md).

## 한국어

- `galerkin-refsol`: **비선형 B-H 곡선 2D 정자기 닫힌 기준해 `refsol.magnetostatics_nonlinear`.** 닫힌 꼴 H(B)·에너지·공에너지 밀도의 Froehlich 곡선 `B = mu0 H + H/(alpha + beta |H|)`(`froehlich_curve`)과 앙페르가 H를 정하는 세 형상(비선형 층 슬래브, 비선형 고리 동축, 비선형 심 긴 솔레노이드)의 장, 에너지, 공에너지, 쇄교 자속. 솔버 없이 유도했고 수치 적분, `W + W' = integral B.H`, `dW'/dI = Lambda`, `refsol.magnetostatics` 선형 극한으로 자체 검사합니다. [refsol.magnetostatics_nonlinear](packages/galerkin-refsol/magnetostatics_nonlinear.md).
