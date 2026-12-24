# Fixed

## English

- `galerkin`: **2D conjugate heat transfer with P2 and SUPG no longer overshoots in flat wall cells.** The SUPG parameter took the streamline length also in its diffusive limit, so in flat wall cells it was far too large: a heated channel (inlet 300 K, walls 310 K, Poiseuille flow, wall cells 5e-4 high and 1 long) rose to 313.61 K with P2, and the developed Re_tau 395 channel profile to 316.39 K, both without a warning (P1 stayed at 310.00 K). P2 now uses the metric parameter `[2 u.G u + 2 (k/rho_c)^2 G:G]^(-1/2)`, and both channels stay within 300–310 K; P1 keeps its 1D parameter, whose manufactured order the metric form would lower from 2.0 to 1.7. A new `TemperatureBoundsWarning` names the place and amount when, with no source, flux or convection, the temperature leaves the range of its prescribed values by more than 1 % of that range. The scikit-fem reference of V5 was regenerated with the metric parameter written independently into its generator; its P1 and unstabilised P2 arrays are bit-identical to the previous record. The measured values that change, all P2 with SUPG:

  | check | before | after |
  |---|---|---|
  | V1 `U = 100` L2 / H1 orders | 3.00 / 2.00 | 3.04 / 2.02 |
  | V2a nodal order; Nusselt error | 3.11; 4.2e-6 | 3.27; 4.1e-6 |
  | V2b nodal, interface order; Nusselt error | 2.93, 3.91; 5.5e-8 | 2.91, 4.4; 8.5e-8 |
  | V2c-4 largest error; lowest temperature | 0.22; −0.053 | 0.21; −0.010 |
  | V5 against scikit-fem (each against its own record) | 8.9e-14 | 8.6e-14 |
  | V5 stored P2-SUPG temperatures | — | up to 7.95 K different (rms 0.42 K) of a 300–1501 K range |

  [2D conjugate heat](docs/packages/galerkin/conjugate_heat.md).

## 한국어

- `galerkin`: **P2와 SUPG를 쓴 2D 공액 열전달이 납작한 벽 셀에서 더는 넘치지 않습니다.** SUPG 매개변수가 확산 극한에서도 유선 길이를 써서, 납작한 벽 셀에서 너무 컸습니다. 가열 수로(입구 300 K, 벽 310 K, Poiseuille 유동, 높이 5e-4·길이 1인 벽 셀)가 P2에서 313.61 K까지, Re_tau 395의 발달 수로 단면으로는 316.39 K까지 올랐고, 경고도 없었습니다(P1은 310.00 K). 이제 P2는 계량 매개변수 `[2 u.G u + 2 (k/rho_c)^2 G:G]^(-1/2)`를 쓰며 두 수로 모두 300–310 K 안에 있습니다. P1은 1D 매개변수를 그대로 둡니다. 계량 형식은 P1의 제조해 차수를 2.0에서 1.7로 낮추기 때문입니다. 새 `TemperatureBoundsWarning`은 열원, 열유속, 대류가 없는데 온도가 지정값 범위를 그 범위의 1 %보다 더 벗어나면 위치와 크기를 알립니다. V5의 scikit-fem 기준값은 계량 매개변수를 생성기에 따로 써 넣어 다시 만들었고, P1과 안정화하지 않은 P2 배열은 이전 기록과 비트까지 같습니다. 바뀐 측정값(모두 P2와 SUPG)은 위 영어 표와 같습니다. [2D 공액 열전달](packages/galerkin/conjugate_heat.md).
