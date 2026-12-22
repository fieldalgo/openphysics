# Fixed

## English

- `galerkin.phase_change`: **the conduction term is evaluated edge by edge, so a step keeps its heat to rounding.** Each edge gives one flux K1_ij (u_j − u_i), used with both signs. Before, K1 u lost about 1e-11 of a step's heat when the Kirchhoff value u was large (about 2000 W/m in a one-step melt of a highly conducting strip); now that loss is 6.6e-14. Every single-material result changes at rounding level (at most 1.2e-10 relative); the P1–P9 verdicts are unchanged. `thermal.phase_change2d`'s one-step D8 check (1e-12), not met on the engine it was registered on (1.5e-11), is met post hoc. The change was adopted after the registered remedies failed (post hoc). The engine page also records a study of Newton failures on nearly uniform strips: the cause is measured, and no candidate cure passed its gates (registered, not met) ([details](docs/packages/galerkin/phase_change.md#the-conduction-sum-and-the-newton-failures)).

## 한국어

- `galerkin.phase_change`: **전도 항을 변마다 계산하므로 한 단계가 열을 반올림 수준까지 지킵니다.** 변마다 플럭스 K1_ij (u_j − u_i) 하나를 만들어 두 부호로 씁니다. 전에는 Kirchhoff 값 u가 클 때(전도가 큰 띠를 한 단계에 녹일 때 약 2000 W/m) K1 u가 단계 열의 약 1e-11을 잃었고, 이제 그 손실은 6.6e-14입니다. 한 재료 결과는 모두 반올림 수준에서 바뀌고(상대 최대 1.2e-10), P1–P9 판정은 같습니다. 그래서 등록한 엔진에서 충족하지 못한(1.5e-11) `thermal.phase_change2d`의 한 걸음 D8 검사(1e-12)가 사후 충족됩니다. 등록한 방법이 실패한 뒤 채택했습니다(사후). 엔진 문서에는 거의 균일한 띠에서의 Newton 실패 연구도 적었습니다. 원인은 쟀고, 시도한 처방은 모두 기준을 넘지 못했습니다(registered, not met)([자세히](packages/galerkin/phase_change.md#전도-합과-newton-실패)).
