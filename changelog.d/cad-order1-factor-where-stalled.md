# Changed

## English

- `simcase` Studio CAD: **a first-order structure is factored where its iteration stalls and the factorization is cheap.** At iteration 300 of the first diagonal run of a structural study solved once, the server foresees the run's iterations from its residual; where they are more than half the run's limit it counts the factorization in a child process limited to 0.15 of the run's memory, and factors the system there when the counted factorization fits the memory limit and costs at most 74,000 multiplications per matrix entry. Otherwise the run goes on with its iterations and bits. NIST CTC-05 at 40 mm: the 3,109 diagonal iterations lost before its factorization are cut to 300. [CAD document version 16 section 25](docs/packages/simcase/cad_document_v16.md).

## 한국어

- `simcase` Studio CAD: **반복이 멈춰 서고 인수분해가 싼 1차 구조는 인수분해합니다.** 한 번만 푸는 구조 연구의 첫 대각 반복이 300번째 반복에 이르면, 서버는 잔차로 그 반복에 필요한 횟수를 내다봅니다. 그 반복 한도의 절반을 넘으면 실행 메모리의 0.15로 묶은 자식 프로세스에서 인수분해를 세고, 센 인수분해가 메모리 한도에 들고 행렬 항 하나당 곱셈이 74,000 이하이면 거기서 계를 인수분해합니다. 그렇지 않으면 반복은 반복 횟수와 비트 그대로 계속됩니다. NIST CTC-05의 40 mm에서는 인수분해 전에 버려지던 대각 반복 3,109회가 300회로 줄어듭니다. [CAD 문서 버전 16 25절](packages/simcase/cad_document_v16.md).
