# Fixed

## English

- `simcase`: **Studio's load factor fields write a tagged array.** The 3D screen wrote Plasticity's and Large deformation's load factors as a plain list, which the document reader refuses beyond 3 numbers (`E-VALUE-FORM`), so a path of 4 or more factors could not run. It now writes `{"values": [...]}`, as the shipped examples do. [Studio 3D](docs/packages/simcase/studio_3d.md#on-the-screen-friction-and-material-models).

## 한국어

- `simcase`: **Studio의 하중 계수 칸이 태그 배열을 씁니다.** 3D 화면이 소성과 대변형의 하중 계수를 일반 목록으로 써서, 문서 읽기가 3개를 넘는 목록을 거부했고(`E-VALUE-FORM`) 계수 4개 이상의 경로는 실행할 수 없었습니다. 이제 배포 예제처럼 `{"values": [...]}`를 씁니다. [Studio 3D](packages/simcase/studio_3d.md#화면에서마찰과-재료-모형).
