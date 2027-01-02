# Added

## English

- `simcase` Studio CAD: **a version 17 document can hold a Buckling study** (CAD document v17, section 17). Studio reads and writes the kind with its `count` (1 to 40; a new study asks for 4 load factors), `element_order` (a new study starts at second order), `bodies`, `acceleration_m_s2` and `mesh`, and says before a run, in plain words, what buckling is, that one factor multiplies every load of the study together, its weight included, and what the run needs or refuses: Young's modulus and Poisson's ratio, a support for every body, a load, and no pair in contact. A study at first order, or with a displacement held at a value other than 0, is said to be refused, and why. The buckling refusals are worded in English and Korean. The results come with the server's record. [Studio workspace guide](docs/packages/simcase/workspace.md).

## 한국어

- `simcase` Studio CAD: **버전 17 문서에 좌굴 스터디를 둘 수 있습니다**(CAD 문서 v17의 17절). Studio는 그 종류를 `count`(1~40, 새 스터디는 하중 배수 4개), `element_order`(새 스터디는 2차로 시작), `bodies`, `acceleration_m_s2`, `mesh`와 함께 읽고 쓰며, 실행 전에 좌굴이 무엇인지, 배수 하나가 스터디의 모든 하중에 무게까지 함께 곱해진다는 것, 실행에 필요하거나 거부되는 것(영률과 푸아송 비, 모든 바디의 지지, 하중, 접촉 쌍 없음)을 쉬운 말로 알려 줍니다. 1차이거나 0이 아닌 값으로 붙잡은 변위가 있으면 실행이 거부된다는 것과 그 까닭을 알려 줍니다. 좌굴 거부는 영어와 한국어로 적습니다. 결과는 서버의 기록과 함께 옵니다. [Studio 작업 공간 안내](packages/simcase/workspace.md).
