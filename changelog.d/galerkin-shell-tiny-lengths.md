# Fixed

## English

- `galerkin`: **thin shells about a nanometre in size are solved correctly.** `solve_shell` gave wrong answers there without a warning: at 1 nm and a thickness of 1/10,000 of the length the displacement was off by 80 % to more than 100,000 times, and it began to go wrong at 1/1000 on finer meshes. At this size the stiffness of a rotation is so much smaller than that of a displacement that the factorization lost it. The equations are now scaled first. In the cases checked (a flat plate, a cylinder and a spherical cap) answers down to that thickness were right at 1 µm and above. A shell too thin for double precision, such as a flat plate with span/thickness of 1e7, is now refused. [Method](docs/packages/galerkin/shell.md#method).

## 한국어

- `galerkin`: **크기가 1 나노미터쯤인 얇은 쉘을 바르게 풉니다.** `solve_shell`이 이런 쉘에 경고 없이 틀린 답을 냈습니다. 크기 1 nm, 두께가 길이의 1/10,000이면 변위가 80 %에서 10만 배 넘게까지 틀렸고, 고운 메시에서는 1/1000부터 어긋나기 시작했습니다. 이 크기에서는 회전의 강성이 변위의 강성보다 너무 작아 행렬을 분해할 때 사라졌습니다. 이제 식의 크기를 먼저 맞춥니다. 확인한 경우(평판, 원통, 구 덮개)에서 그 두께까지는 1 µm 이상의 답이 맞았습니다. 폭/두께가 1e7인 평판처럼 배정밀도로 풀 수 없이 얇은 쉘은 이제 거부합니다. [방법](packages/galerkin/shell.md#방법).
