# Fixed

## English

- `simcase`: **`em.driven3d` refuses a port the solver cannot take with `E-CONTRACT`, not an unknown code.** A port that is not a planar axis-aligned rectangle, a square port, a port or absorbing face touching a non-vacuum region, or a frequency outside a port's single-mode band is refused after meshing, before any factorization; the refusal used the code `E-GEOMETRY`, which is not in physmat's closed list of diagnostic codes, so `simcase.run` ended in `ValueError: unknown diagnostic code 'E-GEOMETRY'` instead of the refusal. It is now `E-CONTRACT`, the code of every kind refusal, at `physics.<entry>.ports`, naming the boundary name. [3D driven EM](docs/packages/simcase/em_driven3d.md).

## 한국어

- `simcase`: **`em.driven3d`가 솔버가 받지 못하는 포트를 알 수 없는 코드가 아니라 `E-CONTRACT`로 거부합니다.** 축에 수직인 평면 직사각형이 아닌 포트, 정사각형 포트, 진공이 아닌 영역에 닿는 포트나 흡수면, 포트의 단일 모드 대역 밖 주파수는 메싱 뒤 인수분해 전에 거부되는데, 그 코드 `E-GEOMETRY`가 physmat의 닫힌 진단 코드 목록에 없어 `simcase.run`이 거부 대신 `ValueError: unknown diagnostic code 'E-GEOMETRY'`로 끝났습니다. 이제 모든 종류 거부의 코드인 `E-CONTRACT`이며, 경로는 `physics.<항목>.ports`이고 경계 이름을 밝힙니다. [3D 구동 EM](packages/simcase/em_driven3d.md).
