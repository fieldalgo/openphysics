# Added

## English

- `simcase`: **The heat of a lubricated line contact.** `"heat": true` in a `mechanics.elastohydrodynamic_contact` document gives the temperature of the oil and of both surfaces, and the film and friction of the warm oil. Beside measured steel disks the friction is 0.8 to 2 times the measured one, against 12 to 176 times without heat. Two of three registered comparisons with these disks are not met and are recorded. [Lubricated contact documents](docs/packages/simcase/elastohydrodynamic_contact.md#heat).
- `galerkin.elastohydrodynamic`: `solve_thermal_line_contact` starts on few nodes and brings in the sliding last where it must. Thick oils that slide, which stopped before, are solved, usually in under 20 s.

## 한국어

- `simcase`: **윤활된 선접촉의 열.** `mechanics.elastohydrodynamic_contact` 문서에 `"heat": true`를 쓰면 기름과 두 표면의 온도, 따뜻해진 기름의 막과 마찰이 나옵니다. 측정한 강철 원판과 비교해 마찰은 측정값의 0.8~2배이고, 열을 빼면 12~176배입니다. 이 원판과 비교한 등록 기준 셋 중 둘은 미충족으로 기록했습니다. [윤활 접촉 문서](packages/simcase/elastohydrodynamic_contact.md#열).
- `galerkin.elastohydrodynamic`: `solve_thermal_line_contact`가 적은 절점에서 시작하고, 필요하면 미끄럼을 마지막에 넣습니다. 전에 멈추던 미끄러지는 진한 기름도 대개 20초 안에 풉니다.
