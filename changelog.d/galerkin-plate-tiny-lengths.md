# Fixed

## English

- `galerkin`: **very thin plates of small size are solved correctly.** `solve_mindlin_plate` and `solve_laminated_plate` gave wrong deflections without a warning, by 2 to many thousands of times. At small lengths the stiffness of a rotation is so much smaller than that of a deflection that the factorization lost it; the equations are now scaled first.
  - Wrong in the cases checked: 1 nm wide with thickness/length of 1e-3 (a laminate, 18 to 30 times) and 1e-4; 1 µm wide with 1e-5 (2 and 7 times); 1 mm wide with 1e-6 (a laminate, 2 times).
  - Right in the cases checked: 1 nm thick or more on 100 µm to 10 mm, and thickness/length of 1e-5 or more from 1 mm up. Look again at earlier results for thinner plates.
  - A plate too thin for double precision, is now refused; where that begins depends on the supports, the mesh and the length (one edge clamped: span/thickness of 1e7 at the latest).
  - [Method](docs/packages/galerkin/mindlin_plate.md#method).

## 한국어

- `galerkin`: **크기가 작고 아주 얇은 판을 바르게 풉니다.** `solve_mindlin_plate`와 `solve_laminated_plate`가 이런 판에 경고 없이 틀린 처짐을 냈습니다. 2배에서 수천 배가 넘게까지 틀렸습니다. 길이가 작으면 회전의 강성이 처짐의 강성보다 너무 작아 행렬을 분해할 때 사라졌습니다. 이제 식의 크기를 먼저 맞춥니다.
  - 확인한 경우 가운데 틀린 것: 폭 1 nm에 두께/길이 1e-3(적층 판, 18배에서 30배)과 1e-4, 폭 1 µm에 1e-5(2배와 7배), 폭 1 mm에 1e-6(적층 판, 2배).
  - 확인한 경우 가운데 맞은 것: 폭 100 µm–10 mm에 두께 1 nm 이상, 폭 1 mm 이상에 두께/길이 1e-5 이상. 이보다 얇은 판의 이전 결과는 다시 확인하십시오.
  - 배정밀도로 풀 수 없이 얇은 판은 이제 거부합니다. 거부가 시작되는 두께는 지지, 메시, 길이에 따라 다릅니다(한 변 고정이면 늦어도 폭/두께 1e7).
  - [방법](packages/galerkin/mindlin_plate.md#방법).
