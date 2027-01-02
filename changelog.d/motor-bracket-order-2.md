# Changed

## English

- Examples: **`motor_bracket_modes` gives its first frequency as 414 Hz instead of 465 Hz** (true: 410 Hz). It is solved on ten-node tetrahedra, without the box that
  refined a part of the wall, in 1.8 s instead of 1.1 s. All four frequencies are within 1.8 % of an independent calculation on a fine mesh. See
  [a motor on a bracket](docs/packages/simcase/mechanics_connections3d.md#a-motor-on-a-bracket).

## 한국어

- 예제: **`motor_bracket_modes`의 첫 진동수가 465 Hz가 아니라 414 Hz입니다**(참값 410 Hz). 10절점 사면체로 풀며, 벽의 한 부분을 촘촘하게 하던 상자는 없앴습니다. 시간은 1.1초에서
  1.8초가 되었습니다. 네 진동수 모두 고운 메시로 따로 푼 값과 1.8 % 안에서 맞습니다. [받침 위의 모터](packages/simcase/mechanics_connections3d.md#받침-위의-모터)를 보십시오.
