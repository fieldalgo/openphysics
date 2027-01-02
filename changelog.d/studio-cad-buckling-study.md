# Added

## English

- `simcase` Studio CAD: **a version 17 document can hold a Buckling study** (CAD document v17, section 17). Studio reads and writes the kind with its `count` (1 to 40; a new study asks for 4 load factors), `element_order` (a new study starts at second order), `bodies`, `acceleration_m_s2` and `mesh`, and says before a run, in plain words, what buckling is, that one factor multiplies every load of the study together, its weight included, and what the run needs or refuses: Young's modulus and Poisson's ratio, a support for every body, a load, and no pair in contact. A study at first order, or with a displacement held at a value other than 0, is said to be refused, and why. The buckling refusals are worded in English and Korean. The results list the load factors with what each means in plain words and, with less weight, the largest stress at that load and where it stands; warn when the part buckles under the loads given or yields before it buckles; draw each buckling shape still or moving; open the prestress as a structural result; and save the table as CSV. [Studio workspace guide](docs/packages/simcase/workspace.md).

## 한국어

- `simcase` Studio CAD: **버전 17 문서에 좌굴 스터디를 둘 수 있습니다**(CAD 문서 v17의 17절). Studio는 그 종류를 `count`(1~40, 새 스터디는 하중 배수 4개), `element_order`(새 스터디는 2차로 시작), `bodies`, `acceleration_m_s2`, `mesh`와 함께 읽고 쓰며, 실행 전에 좌굴이 무엇인지, 배수 하나가 스터디의 모든 하중에 무게까지 함께 곱해진다는 것, 실행에 필요하거나 거부되는 것(영률과 푸아송 비, 모든 바디의 지지, 하중, 접촉 쌍 없음)을 쉬운 말로 알려 줍니다. 1차이거나 0이 아닌 값으로 붙잡은 변위가 있으면 실행이 거부된다는 것과 그 까닭을 알려 줍니다. 좌굴 거부는 영어와 한국어로 적습니다. 결과는 하중 배수와 그 뜻을 쉬운 말로, 그리고 덜 눈에 띄게 그 하중에서의 가장 큰 응력과 그 위치를 보이고, 주어진 하중보다 작은 하중에서 좌굴하거나 좌굴하기 전에 항복하면 경고하며, 좌굴 모양을 정지나 움직임으로 그리고, 초기 응력을 구조 결과로 열고, 표를 CSV로 저장합니다. [Studio 작업 공간 안내](packages/simcase/workspace.md).
