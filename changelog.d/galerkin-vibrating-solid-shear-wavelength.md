# Fixed

## English

- `galerkin`: **a solid vibrating in a fluid warns when its own mesh is too coarse.** `solve_vibroacoustic_exterior_3d` compared the edges with the fluid's wavelength only; a rubber block with 0.5 edges per shear wavelength gave a displacement 68 % off in silence. It now warns below 6 (P1) or 3 (P2) longest edges per shear wavelength of each region. The messages of a slow or failed iteration name a soft solid as a cause and say what helps. No result changes. [A solid vibrating in an unbounded fluid](docs/packages/galerkin/vibroacoustics3d_exterior.md#contract).

## 한국어

- `galerkin`: **유체 속에서 진동하는 고체가 자기 메시가 거칠 때 경고합니다.** `solve_vibroacoustic_exterior_3d`는 변을 유체의 파장과만 견주어, 전단 파장마다 변이 0.5개뿐인 고무 블록에서 68 % 틀린 변위를 말없이 냈습니다. 이제 영역마다 전단 파장에 가장 긴 변이 6개(P1) 또는 3개(P2)보다 적게 들어가면 경고합니다. 느리거나 실패한 반복의 메시지는 연한 고체를 원인으로 들고 할 일을 말합니다. 결과는 바뀌지 않습니다. [무한 유체 속에서 진동하는 고체](packages/galerkin/vibroacoustics3d_exterior.md#계약).
