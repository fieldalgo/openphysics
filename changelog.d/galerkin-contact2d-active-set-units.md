# Fixed

## English

- `galerkin.contact2d`: **2D frictional contact no longer depends on the size of the problem.** The active-set tests compared a pressure with `c` times a weighted gap (m²), with `c = E_max / (shortest slave edge)`, so the comparison changed with the unit of length. Sheared blocks 32 times as large as the tests' (tens of metres) or more stopped with "active, stick and slip sets cycle". `c` is now `E_max / (shortest slave edge × longest contact boundary)`. The same problem from 2⁻³⁰ to 2¹³ times its size gives bit-identical results, and the 59 public results of the 2D contact tests are bit-identical to before. [Validation of friction](docs/packages/galerkin/contact2d.md#validation-of-friction).

## 한국어

- `galerkin.contact2d`: **2D 마찰 접촉이 더는 문제의 크기에 좌우되지 않습니다.** 능동 집합 판정은 압력을 `c` 곱하기 가중 틈(m²)과 비교하는데, `c = E_max / (가장 짧은 slave 변)`이어서 비교가 길이 단위에 따라 달라졌습니다. 시험보다 32배 이상 큰(수십 m) 전단 블록은 "active, stick and slip sets cycle" 오류로 멈췄습니다. 이제 `c`는 `E_max / (가장 짧은 slave 변 × 가장 긴 접촉 경계)`입니다. 같은 문제를 2⁻³⁰–2¹³배로 풀어도 결과가 비트까지 같고, 2D 접촉 시험의 공개 결과 59개도 변경 전과 비트까지 같습니다. [마찰 검증](packages/galerkin/contact2d.md#마찰-검증).
