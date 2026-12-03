# Changed

## English

- `simcase` Studio: **Studio takes at most 256 shapes in a flat geometry block.** Resolving a flat block (no `version`) subtracts every later shape from each, so its cost grows with the square of the shape count: small disjoint squares in the waveguide example took 12.2 s to mesh at 512, 148 s at 2048 and over 600 s at 4096, well within the 1 MiB body. The limit comes from a rule fixed before measuring (the largest power of two from 64 at which `/api/validate` and `/api/mesh` each answered in 10 s or less; 256 meshed in 3.2 s). Every Studio route that reads a `{"doc": ...}` body now refuses a larger block first, with *257 shapes in a flat geometry block; Studio takes at most 256.* at `geometry.shapes`, 400 with `E-DOMAIN`. The heat and Joule routes keep their own limit of 64 shapes. Python and the command line are not limited. [Security](docs/security.md).

## 한국어

- `simcase` Studio: **Studio는 평면 형상 블록의 도형을 최대 256개까지 받습니다.** 평면 블록(`version` 없음)을 풀 때는 각 도형에서 뒤의 모든 도형을 빼므로 비용이 도형 수의 제곱으로 늘어납니다. 도파로 예제에 넣은 떨어진 작은 정사각형의 메시는 512개 12.2초, 2048개 148초, 4096개 600초 넘게 걸렸고, 모두 1 MiB 본문 안이었습니다. 한도는 측정 전에 정한 규칙(`/api/validate`와 `/api/mesh`가 각각 10초 안에 답한, 64부터의 가장 큰 2의 거듭제곱; 256개 메시 3.2초)에서 나왔습니다. 이제 `{"doc": ...}` 본문을 읽는 모든 Studio 경로는 더 큰 블록을 가장 먼저 `geometry.shapes`에서 *257 shapes in a flat geometry block; Studio takes at most 256.*로, `E-DOMAIN`과 함께 400으로 거부합니다. 열과 Joule 경로는 자기 한도인 도형 64개를 그대로 씁니다. Python과 명령줄은 제한하지 않습니다. [보안](security.md).
