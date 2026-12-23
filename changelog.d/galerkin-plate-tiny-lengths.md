# Fixed

## English

- `galerkin`: **thin plates about a nanometre in size are solved correctly.** `solve_mindlin_plate` and `solve_laminated_plate` gave wrong answers there without a warning: with 32 × 32 cells at 1 nm the deflection of a laminate with a thickness of 1/1000 of the length was off by 30 times, and that of both plates at 1/10,000 by 4 to 400 times. The stiffness of a rotation is so much smaller than that of a deflection at this size that the factorization lost it; the equations are now scaled first. In the cases checked the answers at 1 µm were right. A plate too thin for double precision, with span/thickness of 1e7, is now refused. [Method](docs/packages/galerkin/mindlin_plate.md#method).

## 한국어

- `galerkin`: **크기가 1 나노미터쯤인 얇은 판을 바르게 풉니다.** `solve_mindlin_plate`와 `solve_laminated_plate`가 이런 판에 경고 없이 틀린 답을 냈습니다. 크기 1 nm, 32 × 32칸에서 두께가 길이의 1/1000인 적층 판의 처짐이 30배, 1/10,000이면 두 판 모두 4배에서 400배 틀렸습니다. 이 크기에서는 회전의 강성이 처짐의 강성보다 너무 작아 행렬을 분해할 때 사라졌습니다. 이제 식의 크기를 먼저 맞춥니다. 확인한 경우에서 1 µm의 답은 맞았습니다. 폭/두께가 1e7이라 배정밀도로 풀 수 없이 얇은 판은 이제 거부합니다. [방법](packages/galerkin/mindlin_plate.md#방법).
