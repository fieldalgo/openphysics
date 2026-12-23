# Added

## English

- Give every load its own load factors in `solve_j2_plasticity_3d`, `solve_chaboche_plasticity_3d` and `solve_drucker_prager_3d` with `load_cases`: a constant confining pressure under a rising axial load, a bolt preload before a service load, or cycles out of phase. Calls without it return bit-identical results, plus the new empty field `load_case_names`. Finite-strain plasticity keeps one factor. [Usage, validation and limits](docs/packages/galerkin/plasticity3d.md#loads-with-their-own-factors)

## 한국어

- `solve_j2_plasticity_3d`, `solve_chaboche_plasticity_3d`, `solve_drucker_prager_3d`에서 `load_cases`로 하중마다 계수를 따로 줄 수 있습니다. 구속 압력을 일정하게 두고 축 하중만 올리거나, 볼트를 먼저 조인 뒤 사용 하중을 주거나, 위상이 다른 반복 하중을 줍니다. 쓰지 않으면 결과는 비트까지 같고, 비어 있는 새 필드 `load_case_names`만 더해집니다. 대변형 소성은 계수가 하나 그대로입니다. [사용법, 검증, 한계](packages/galerkin/plasticity3d.md#하중마다-다른-계수)
