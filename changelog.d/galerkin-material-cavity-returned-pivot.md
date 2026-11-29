# Fixed

## English

- `galerkin`: **the material cavity's returned eigenvectors keep their phase convention when coefficients tie in magnitude.** `MaterialCavityResult` promises that each mode's largest-magnitude edge coefficient is real and positive. The solver set the phase on the unscaled free-edge vector and then divided by sqrt(L). On the symmetric Kuhn box most modes have 4- or 8-fold exact magnitude ties among edges of opposite sign, and that division can re-round a one-ulp lead into a tie. The returned argmax was then a tied entry of opposite sign: 1 of 18 scanned `solve_material_cavity_box` cases on main, with a real part of -0.527. Under the Sandybridge OpenBLAS kernel it was an entry carrying 1e-14 of phase roundoff. The convention is now checked on the returned coefficients. A mode that breaks it is rotated by the phase of the first tied entry (within 1e-12 of the largest) that stays the largest after the rotation. Modes that meet it are unchanged bit for bit. k² and every other output are unaffected. [Material cavity](docs/packages/galerkin/material_cavity.md#result).

## 한국어

- `galerkin`: **계수의 크기가 같을 때도 재료 공진기가 반환하는 고유벡터가 위상 규약을 지킵니다.** `MaterialCavityResult`는 각 모드에서 크기가 가장 큰 에지 계수가 양의 실수라고 약속합니다. 솔버는 축척 전 자유 에지 벡터에서 위상을 맞춘 뒤 sqrt(L)로 나눴습니다. 대칭인 Kuhn 상자에서는 대부분의 모드에 부호가 반대인 에지 사이의 4중·8중 정확한 크기 동률이 있고, 이 나눗셈이 1 ulp 차이를 다시 반올림해 동률로 만들 수 있습니다. 그러면 반환된 argmax가 부호가 반대인 동률 항목이 되었습니다. main에서 훑어본 `solve_material_cavity_box` 18개 경우 가운데 1개였고, 실수부는 -0.527이었습니다. Sandybridge OpenBLAS 커널에서는 위상 반올림 1e-14를 지닌 항목이었습니다. 이제 규약을 반환되는 계수에서 확인합니다. 규약을 어기는 모드는 크기가 가장 큰 값의 1e-12 이내인 동률 항목 가운데 회전 뒤에도 가장 큰 첫 항목의 위상으로 회전합니다. 규약을 지키는 모드는 비트까지 그대로입니다. k²와 다른 출력은 바뀌지 않습니다. [재료 공진기](packages/galerkin/material_cavity.md#결과).
