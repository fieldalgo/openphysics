# Fixed

## English

- `galerkin`: **very thin shells of small size are solved correctly.** `solve_shell` and `solve_laminated_shell` gave wrong displacements without a warning, by 80 % to many thousands of times. At small lengths the stiffness of a rotation is so much smaller than that of a displacement that the factorization lost it; the equations are now scaled first.
  - Wrong in the cases checked: 1 nm wide with thickness/length of 1e-3 (tilted plates, 40 to 500 times) and 1e-4; 1 µm wide with 1e-5 (a tilted cantilever plate 16 times, pulled in its plane 6,000 times); 1 mm wide with 1e-6 (tilted plates, off by half to 50 times); 100 µm wide and 0.34 nm thick (100 %).
  - Right in the cases checked: 5 nm thick or more on 100 µm to 10 mm, and thickness/length of 1e-5 or more from 1 mm up. Look again at earlier results for thinner shells.
  - A shell too thin for double precision, such as a flat cantilever plate with span/thickness of 1e7, is now refused.
  - [Method](docs/packages/galerkin/shell.md#method).

## 한국어

- `galerkin`: **크기가 작고 아주 얇은 쉘을 바르게 풉니다.** `solve_shell`과 `solve_laminated_shell`이 이런 쉘에 경고 없이 틀린 변위를 냈습니다. 80 %에서 수천 배가 넘게까지 틀렸습니다. 길이가 작으면 회전의 강성이 변위의 강성보다 너무 작아 행렬을 분해할 때 사라졌습니다. 이제 식의 크기를 먼저 맞춥니다.
  - 확인한 경우 가운데 틀린 것: 폭 1 nm에 두께/길이 1e-3(기울어진 판, 40배에서 500배)과 1e-4, 폭 1 µm에 1e-5(기울어진 외팔판 16배, 면 안에서 당기면 6,000배), 폭 1 mm에 1e-6(기울어진 판, 절반에서 50배까지), 폭 100 µm에 두께 0.34 nm(100 %).
  - 확인한 경우 가운데 맞은 것: 폭 100 µm–10 mm에 두께 5 nm 이상, 폭 1 mm 이상에 두께/길이 1e-5 이상. 이보다 얇은 쉘의 이전 결과는 다시 확인하십시오.
  - 폭/두께가 1e7인 평평한 외팔판처럼 배정밀도로 풀 수 없이 얇은 쉘은 이제 거부합니다.
  - [방법](packages/galerkin/shell.md#방법).
