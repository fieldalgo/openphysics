# Fixed

## English

- `simcase`: **the check that Studio's structure and natural frequency record fixtures are the route's records passes on any BLAS kernel.** It compared every value exactly, so on a CPU whose OpenBLAS kernel rounds the elastic and eigen solves differently (Haswell instead of SkylakeX) it failed at the 11th to 13th significant digit. Keys, strings, integers, the document, the mesh and the mesh arrays are still compared exactly. A solve result is compared within 1e-9 of its scale, and a float32 solve array within 1e-6 of its largest entry. The largest difference measured over five OpenBLAS kernels is 9.2e-13 and 1.5e-8. Changed results are still caught. [Studio 3D checks](docs/packages/simcase/studio_3d.md#checks).

## 한국어

- `simcase`: **Studio 구조·고유진동수 기록 고정본이 경로의 기록인지 보는 검사가 어떤 BLAS 커널에서도 통과합니다.** 전에는 모든 값을 정확히 비교해서, OpenBLAS 커널이 탄성·고유값 풀이를 다르게 반올림하는 CPU(SkylakeX 대신 Haswell)에서는 유효숫자 11–13째 자리에서 실패했습니다. 키·문자열·정수·문서·메시·메시 배열은 여전히 정확히 비교합니다. 풀이 결과는 그 크기의 1e-9 안, float32 풀이 배열은 최대 원소의 1e-6 안에서 비교합니다. OpenBLAS 커널 다섯 개에서 잰 최대 차이는 9.2e-13과 1.5e-8입니다. 결과가 바뀌면 여전히 잡습니다. [Studio 3D 검사](packages/simcase/studio_3d.md#검사).
