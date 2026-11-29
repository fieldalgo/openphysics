# Added

## English

- `galerkin`: **`galerkin.shape.extend_velocity` takes an (S, N, 2) or (S, N, 3) stack of velocities on the same known nodes and factors the Laplace matrix once for all of them.** Each column is still solved on its own with that SuperLU factor, so entry s is bit for bit the single-velocity result (one solve of several columns would round differently); a single call now also shares one factor between its components, with the numbers of the per-component `spsolve` it replaced. A design study with one velocity per parameter no longer pays a factorization per component and parameter. Measured on Linux with one thread, ten velocities on a 120×60 rectangle: 0.79 s as ten calls before, 0.39 s as ten calls and 0.065 s as one stacked call now; on a 14³ box 1.27, 0.63 and 0.084 s. Checked: stacked and single results are bit-identical to those of the code before this change on 2D and 3D meshes with both methods; the internal column solve equals `spsolve` and the single factored solve for real and complex data; the affine motion is reproduced to 1e-12. [Mesh velocity](docs/packages/galerkin/shape_derivative.md#the-mesh-velocity).

## 한국어

- `galerkin`: **`galerkin.shape.extend_velocity`가 같은 known 노드에 대한 속도 (S, N, 2) 또는 (S, N, 3) 묶음을 받아 라플라스 행렬을 한 번만 인수분해합니다.** 열은 여전히 그 SuperLU 인수로 하나씩 풀므로 s번째 항목은 속도 하나로 부른 결과와 비트 단위로 같습니다(여러 열을 한 번에 푸는 풀이는 반올림이 달라짐). 한 번의 호출도 이제 성분들이 인수 하나를 함께 쓰며, 값은 이전의 성분별 `spsolve`와 같습니다. 매개변수마다 속도 하나를 쓰는 설계 연구가 성분·매개변수마다 인수분해 비용을 내지 않습니다. Linux 1스레드에서 속도 열 개: 120×60 직사각형은 이전 호출 열 번 0.79 s, 지금 호출 열 번 0.39 s, 묶음 호출 한 번 0.065 s; 14³ 상자는 1.27, 0.63, 0.084 s. 검사: 2D·3D 메시와 두 방법에서 묶음·단일 결과가 이 변경 전 코드와 비트 동일; 내부 열 풀이가 실수·복소 자료에서 `spsolve` 및 단일 인수 풀이와 같음; 아핀 이동을 1e-12로 재현. [메시 속도](packages/galerkin/shape_derivative.md#메시-속도).
