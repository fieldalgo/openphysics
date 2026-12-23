# Added

## English

- `meshloom`: **`unfold` cuts anew the triangles of flat faces that fold beside a curved edge**, for a finished mesh that ten-node tetrahedra with curved edges are to use. Studio CAD's preparation of such meshes now runs this step in the compiled kernel instead of Python: the result is the same to the last bit, and on the largest package measured the step takes 0.04 s instead of 1.5 s. [Flat faces beside curved edges](docs/packages/meshloom/overview.md#flat-faces-beside-curved-edges)

## 한국어

- `meshloom`: **`unfold`가 휘어진 모서리 옆에서 접히는 평면의 삼각형을 다시 자릅니다.** 모서리가 휘어진 10절점 사면체에 쓸 완성된 메시를 위한 함수입니다. Studio CAD가 그런 메시를 맞출 때 이 단계는 이제 Python이 아니라 컴파일된 커널에서 돕니다. 결과는 마지막 비트까지 같고, 잰 것 가운데 가장 큰 패키지에서 1.5초 걸리던 것이 0.04초입니다. [휘어진 모서리 옆의 평면](packages/meshloom/overview.md#휘어진-모서리-옆의-평면)
