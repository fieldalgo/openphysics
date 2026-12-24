# Fixed

## English

- `galerkin.electrochemistry`: **Butler–Volmer electrodes keep their accuracy at small overpotentials.** The current was the difference of two exponentials, which loses the overpotential to rounding when it is small. A cell at 1e-8 V, or from 1e-12 to 1e-16 V, could be refused with `ElectrochemistryConvergenceError`, and at 1e-20 V the potential was zero without an error. For exponents up to 1 the current is now formed with `expm1`, and the answer follows the linear law down to 1e-20 V within 1e-10. [Electrochemistry](docs/packages/galerkin/electrochemistry.md).

## 한국어

- `galerkin.electrochemistry`: **Butler–Volmer 전극이 작은 과전압에서도 정확도를 지킵니다.** 전류를 두 지수의 차로 계산해, 과전압이 작으면 반올림에 묻혔습니다. 1e-8 V나 1e-12–1e-16 V를 건 셀은 `ElectrochemistryConvergenceError`로 거절될 수 있었고, 1e-20 V에서는 오류 없이 전위가 0이었습니다. 이제 지수가 1 이하이면 `expm1`로 계산하며, 답이 1e-20 V까지 선형 식을 1e-10 안에서 따릅니다. [전기화학](packages/galerkin/electrochemistry.md).
