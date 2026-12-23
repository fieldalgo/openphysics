# Fixed

## English

- `galerkin`: **natural frequencies of micrometre parts.** `solve_structural_modes_3d` refused a 1 µm cantilever with "structural eigenpair residual exceeds 1e-6": ARPACK's convergence test has an absolute floor, and 1/ω² in s² lies below it for small parts, so the iteration stopped too early. Response spectra and random vibration of a 1 µm part were refused or lost accuracy without an error (stresses up to 3e-7 off), depending on the number of modes. The stiffness is now divided by a power of two before the solve. The same part from 1 nm to 1 km gives the same modes within 5e-12. `random_vibration3d`, `response_spectrum3d` and the frame modes use the same solve. At ordinary sizes, 303 public results of their tests are bit-identical to before. [Size of the part](docs/packages/galerkin/structural_modes3d.md#cantilever-verification).

## 한국어

- `galerkin`: **마이크로미터 부품의 고유진동수.** `solve_structural_modes_3d`가 1 µm 외팔보를 "structural eigenpair residual exceeds 1e-6" 오류로 거절했습니다. ARPACK의 수렴 판정에 절대 하한이 있는데, 작은 부품에서는 s² 단위의 1/ω²이 그보다 작아 반복이 일찍 멈췄기 때문입니다. 1 µm 부품의 응답 스펙트럼과 랜덤 진동은 모드 수에 따라 거절되거나, 오류 없이 정확도를 잃었습니다(응력 최대 3e-7). 이제 풀기 전에 강성을 2의 거듭제곱으로 나눕니다. 같은 부품을 1 nm–1 km로 풀면 모드가 5e-12 안에서 같습니다. `random_vibration3d`, `response_spectrum3d`, 프레임 모드도 같은 풀이를 씁니다. 보통 크기에서는 관련 시험의 공개 결과 303개가 변경 전과 비트까지 같습니다. [부품의 크기](packages/galerkin/structural_modes3d.md#외팔보-검증).
