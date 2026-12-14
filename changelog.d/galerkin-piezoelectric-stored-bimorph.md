# Added

## English

- Tests: **2D piezoelectricity against stored scikit-fem values of a PZT-5H bimorph.** A new case, registered after the first stored comparison's P2 displacement missed its gate: a `10 mm × 1 mm` cantilever of two PZT-5H layers poled `+y` and `-y`, electrodes `+50 V`, `-50 V` and `0 V` on the middle plane, solved blind by an independent scikit-fem implementation. `tests/galerkin/test_crosscheck_skfem_piezoelectric_bimorph.py` asserts displacement, potential, electrode charges and tip deflection, P1 and P2, within the registered `max(1e-10, 10 ×` the two round-off floors`)`; all eight meet it (P2 displacement `1.15e-9` against `1.24e-8`). The floors of this case are large, so the comparison catches only defects above about `1e-8` relative in the P2 displacement; the docs state the threshold sizes. [2D piezoelectricity](docs/packages/galerkin/piezoelectric.md#validation).

## 한국어

- 시험: **2D 압전을 PZT-5H 바이모프의 저장된 scikit-fem 값과 비교합니다.** 첫 저장값 비교의 P2 변위가 문턱에 미달한 뒤 등록한 새 사례입니다. `+y`·`-y`로 분극한 PZT-5H 두 층의 `10 mm × 1 mm` 외팔보에 `+50 V`, `-50 V`, 중간면 `0 V` 전극을 걸고, 독립 scikit-fem 구현으로 맹검 풀었습니다. `tests/galerkin/test_crosscheck_skfem_piezoelectric_bimorph.py`가 P1·P2의 변위, 전위, 전극 전하, 끝 처짐을 등록 문턱 `max(1e-10, 10 ×` 두 반올림 바닥`)`으로 단언하며, 여덟 지표 모두 충족합니다(P2 변위 `1.15e-9` 대 `1.24e-8`). 이 사례의 바닥이 커서 P2 변위에서 상대 약 `1e-8`보다 큰 결함만 잡으며, 문서에 문턱 크기를 적었습니다. [2D 압전](packages/galerkin/piezoelectric.md#검증).
