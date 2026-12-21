# Added

## English

- `galerkin`: **worker threads for large 3D assembly and for the CG iterations of 3D heat and elasticity.** With `OPENPHYSICS_GALERKIN_THREADS` above one (the default stays one), the chunked CSR assembly of 3D P1 meshes above 131,072 tetrahedra computes each chunk's element matrices, entry positions and edge keys on worker threads, and adds them in chunk order. The CG matrix-vector product of the 3D heat and elasticity solves above 10,000 unknowns runs as row blocks that share the matrix's arrays. Every result is bit-for-bit the same at any thread count and the same as before, checked on whole solves of 196,608 tetrahedra and on the 3D heat and elasticity suites run at 4 threads. On 4 cores: 3D elasticity on 201,720 unknowns 2.75× faster, 3D heat on 3,072,000 tetrahedra 1.49×, assembly 1.51×, the CG product 3.7×. The registered first run's assembly speedup of 1.37 against a gate of 1.4 is reported as not met. [Worker threads](docs/packages/galerkin/threads.md).

## 한국어

- `galerkin`: **큰 3D 조립과 3D 열·탄성의 CG 반복에 작업 스레드.** `OPENPHYSICS_GALERKIN_THREADS`가 1보다 크면(기본값은 그대로 1) 사면체 131,072개를 넘는 3D P1 메시의 청크 CSR 조립이 청크마다 요소 행렬, 항목 위치, 변 키를 작업 스레드에서 계산하고 청크 순서대로 더합니다. 미지수 10,000개를 넘는 3D 열·탄성 풀이의 CG 행렬-벡터 곱은 행렬 배열을 함께 쓰는 행 블록으로 돕니다. 모든 결과는 스레드 수와 상관없이 비트 단위로 같고 전과도 같습니다. 사면체 196,608개의 풀이 전체와 4스레드로 돌린 3D 열·탄성 스위트로 확인했습니다. 4코어에서 3D 탄성(미지수 201,720개) 2.75배, 3D 열(사면체 3,072,000개) 1.49배, 조립 1.51배, CG 곱 3.7배 빨라집니다. 등록한 첫 실행의 조립 속도 향상 1.37(기준 1.4)은 미충족으로 보고합니다. [작업 스레드](packages/galerkin/threads.md).
