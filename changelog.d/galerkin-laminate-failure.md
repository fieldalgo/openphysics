# Added

## English

- `galerkin`: **`galerkin.laminate_failure`, failure of composite laminates.** Ply stresses through the thickness, from section forces or from a laminated plate or shell result; failure index, mode and `mechanical_reserve_factor` (thermal stresses held fixed) by maximum stress, Tsai–Hill, Tsai–Wu, Hashin and Puck's inter-fibre criterion; and first-ply to last-ply failure of a section by ply discount. Strengths and retained stiffness are always the caller's input. The ply stresses, 15 first-ply loads and a last-ply load of published laminates are reproduced to their printed digits, and Puck's modes agree with a search over the fracture angle within 1e-8. Three registered bounds are not met: ply stresses on a plate converge at first order, as the element's moments do; Hashin's index jumps where the fibre stress turns tensile; and a published Hashin envelope shows the matrix mode alone. What ply discount cannot predict is listed. [Failure of composite laminates](docs/packages/galerkin/laminate_failure.md).
- `galerkin`: shell results gain `strain` and `curvature` of the reference surface in each facet's frame.
- `physmat`: sixteen quantity names for ply strengths, criterion parameters, retained stiffness, failure results and load factors; `membrane_force_per_width` and `moment_per_width` gain the api place.

## 한국어

- `galerkin`: **복합재 적층판의 파손 `galerkin.laminate_failure`.** 단면 합력이나 적층 판·쉘 결과에서 두께 방향 층 응력을 구하고, 최대 응력·Tsai–Hill·Tsai–Wu·Hashin·Puck 섬유 사이 기준으로 파손 지수, 모드, `mechanical_reserve_factor`(열응력은 고정)를 줍니다. 층 강성 저감으로 단면의 첫 층부터 마지막 층까지의 파손도 구합니다. 강도와 남는 강성은 언제나 사용자가 넣습니다. 발표된 적층판의 층 응력, 첫 층 파손 하중 15개, 마지막 층 파손 하중을 인쇄된 자리까지 재현하고, Puck의 모드는 파손면 각도 탐색과 1e-8 이내로 맞습니다. 등록 한계 셋은 못 미칩니다. 판의 층 응력은 요소의 모멘트처럼 1차로 수렴하고, Hashin 지수는 섬유 응력이 인장이 되는 곳에서 뛰며, 발표된 Hashin 포락선 하나는 기지 모드만 그린 것입니다. 층 강성 저감이 예측하지 못하는 것도 적었습니다. [복합재 적층판의 파손](packages/galerkin/laminate_failure.md).
- `galerkin`: 쉘 결과에 각 facet 좌표계의 기준면 변형률 `strain`과 곡률 `curvature`가 생깁니다.
- `physmat`: 층 강도, 기준의 매개변수, 남는 강성, 파손 결과, 하중 배수의 물리량 이름 열여섯. `membrane_force_per_width`와 `moment_per_width`에 api 자리가 생깁니다.
