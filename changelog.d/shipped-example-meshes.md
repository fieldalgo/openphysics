# Changed

## English

- `simcase`: **the shipped cogging example has four times the radial divisions, and its peak torque is 0.273 N m instead of 0.322** (converged: 0.271). [Rotating machines](docs/packages/simcase/em_rotating_machine2d.md).
- `simcase`: **the shipped inrush example ends at 5 µs instead of 47.5 with as many steps, and its largest current is 20.0 A instead of 22.1**, the V/R that this circuit never exceeds. [3D eddy currents in time](docs/packages/simcase/em_transient_eddy3d.md).
- `simcase`: **`em.transient_eddy2d` raises `W-CURRENT-STEP`, as the 3D kind does**, when a prescribed current does not start at 0 or a table jumps later: the largest field, potential and Joule power then depend on the time step. The kind takes `accept` for it. [How the rule was judged, and the gates it missed](docs/packages/simcase/em_transient_eddy2d.md#validation).

## 한국어

- `simcase`: **배포한 코깅 예제의 반지름 분할이 네 배가 되어, 최대 토크가 0.322에서 0.273 N m으로 바뀌었습니다**(수렴한 값 0.271). [회전 기계](packages/simcase/em_rotating_machine2d.md).
- `simcase`: **배포한 돌입 전류 예제가 같은 걸음 수로 47.5 대신 5 µs까지 풀어, 최대 전류가 22.1에서 20.0 A로 바뀌었습니다.** 이 회로가 넘을 수 없는 V/R입니다. [3D 과도 와전류](packages/simcase/em_transient_eddy3d.md).
- `simcase`: **`em.transient_eddy2d`도 3D처럼 `W-CURRENT-STEP`을 냅니다.** 지정한 전류가 0에서 시작하지 않거나 표가 뒤에서 뛰면 최대 장, 전위, 줄열이 시간 간격에 달립니다. 이 종류가 그 경고의 `accept`를 받습니다. [규칙의 판정과 충족하지 못한 기준](packages/simcase/em_transient_eddy2d.md#검증).
