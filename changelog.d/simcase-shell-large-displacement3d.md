# Added

## English

- `mechanics.shell_large_displacement3d` documents follow a shell with large deflection as its load grows, through buckling and snap-through, without Python. They take the document of `mechanics.shell3d` with a `path` (arc length or given load factors), and an `imperfection` for panels that must leave their flat shape. Every state says whether it is stable; a load that the shell does not carry, a bifurcation, a jump, and a pushing force that peaks each have a warning. The answers equal the engine's bit for bit; a published snap-through agrees within 1.4 %, the elastica within 0.02 %. Example: `shell_roof_snap_through`. [Usage and validation](docs/packages/simcase/shell_large_displacement3d.md).
- `W-SMALL-STRAIN` on plates and shells and `W-DEFLECTION-LARGE` on laminates now name this type and what to change in the document.
- `galerkin.shell_path` results give `prescribed_value_work`, the work of moving the prescribed values per unit of the load factor. Where it falls, a shell pushed by a force would snap.

## 한국어

- `mechanics.shell_large_displacement3d` 문서로 하중이 커지는 동안 큰 처짐의 쉘을 좌굴과 뛰어넘기를 지나 Python 없이 따라갈 수 있습니다. `mechanics.shell3d`의 문서에 `path`(호장법이나 주어진 하중 계수)를 더하고, 평평한 모양을 벗어나야 하는 패널에는 `imperfection`을 줍니다. 상태마다 안정한지 알리며, 쉘이 견디지 못하는 하중, 분기점, 건너뜀, 미는 힘이 가장 커졌다가 줄어드는 곳을 각각 경고합니다. 답은 엔진과 비트까지 같습니다. 발표된 뛰어넘기와 1.4 % 안에서, 탄성 곡선과 0.02 % 안에서 맞습니다. 예제: `shell_roof_snap_through`. [사용법과 검증](packages/simcase/shell_large_displacement3d.md).
- 판과 쉘의 `W-SMALL-STRAIN`과 적층판의 `W-DEFLECTION-LARGE`가 이제 이 유형의 이름과 문서에서 바꿀 것을 알려 줍니다.
- `galerkin.shell_path`의 결과가 `prescribed_value_work`를 줍니다. 하중 배수 1당 정해 준 값을 움직이는 일이며, 이것이 줄어드는 곳에서 힘으로 미는 쉘은 뛰어넘습니다.
