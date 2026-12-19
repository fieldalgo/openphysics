# Added

## English

- galerkin: **fatigue life from a load history**. `galerkin.fatigue.rainflow_count` counts cycles with the ASTM E1049 3-point rainflow method, once or as a repeating history. `basquin_damage` adds Miner's damage over a Basquin S–N curve, with an optional Goodman, Gerber or Smith–Watson–Topper mean stress correction. `coffin_manson_damage` does the same for a plastic strain history (low-cycle, for solder joints). `equivalent_stress` reduces stress tensors, for example the element stresses of a 3D thermal-stress history, to a signed von Mises or largest principal stress. The count matches the standard's published example exactly. Damages match closed forms to 1e-15, and a restrained bar under thermal cycles matches to 1.5e-14. One registered invariance criterion was not met because of input rounding. physmat registers five fatigue constants. [Usage, validation and limits](docs/packages/galerkin/fatigue.md).

## 한국어

- galerkin: **하중 이력으로 피로 수명을 구합니다**. `galerkin.fatigue.rainflow_count`는 ASTM E1049 3점 rainflow 방법으로 주기를 셉니다. 이력을 한 번 세거나 되풀이되는 이력으로 셀 수 있습니다. `basquin_damage`는 Basquin S–N 곡선으로 Miner 손상을 더하며, Goodman·Gerber·Smith–Watson–Topper 평균 응력 보정을 고를 수 있습니다. `coffin_manson_damage`는 소성 변형률 이력(솔더 접합 같은 저주기)에 같은 일을 합니다. `equivalent_stress`는 3D 열응력 이력의 요소 응력 같은 응력 텐서를 부호 있는 von Mises 응력이나 최대 주응력으로 줄입니다. 세기는 표준의 공개 예와 정확히 같습니다. 손상은 닫힌 꼴과 1e-15 안에서 맞고, 열 주기를 받는 구속 막대에서는 1.5e-14 안에서 맞습니다. 등록한 불변성 기준 하나는 입력 반올림 때문에 미달입니다. physmat에 피로 상수 다섯 개를 등록했습니다. [사용법, 검증, 한계](packages/galerkin/fatigue.md).
