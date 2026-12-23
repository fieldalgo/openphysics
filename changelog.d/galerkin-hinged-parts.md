# Fixed

## English

- `solve_piezoelectric_3d`, `solve_piezoelectric_harmonic_3d` at 0 Hz, `optimize_compliance_3d` and `evaluate_compliance_3d` refuse a part that meets the rest only along a line or at a point and that no support holds. The piezoelectric solve returned displacements of 1e6 to 9e7 m for such parts.
- `galerkin.rotating_modes3d`: such a part is solved where the spin holds it, like a hinged blade, and its frequencies no longer depend on the node numbers; it is refused where the centrifugal force turns it or nothing holds it. `critical_speeds_3d` refuses it. [Limits](docs/packages/galerkin/rotating_modes3d.md#limits).

## 한국어

- `solve_piezoelectric_3d`, 0 Hz의 `solve_piezoelectric_harmonic_3d`, `optimize_compliance_3d`, `evaluate_compliance_3d`가 나머지와 선이나 점으로만 만나고 지지가 잡지 않는 부분을 거부합니다. 압전 풀이는 그런 부분에 1e6–9e7 m의 변위를 돌려주었습니다.
- `galerkin.rotating_modes3d`: 경첩에 매달린 날개처럼 회전이 잡는 부분은 풀고, 그 진동수는 이제 절점 번호에 따라 달라지지 않습니다. 원심력이 그 부분을 돌리거나 잡는 것이 없으면 거부합니다. `critical_speeds_3d`는 이런 부분을 거부합니다. [한계](packages/galerkin/rotating_modes3d.md#한계).
