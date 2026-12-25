# Changed

## English

- Tests: `tests/simcase/test_studio_cad_shared_graded_edge.py` builds a small rounded wedge whose vertex stands 5e-4 mm off its rounding's circle, puts it in an air box and checks that the edge the part and the air share has one set of samples: no two points of the PLC closer than 1e-4 mm. Before the twin edges took one row, its two settings left such pairs (NIST STC-10 e2 had 18 in its air box).

## 한국어

- 시험: `tests/simcase/test_studio_cad_shared_graded_edge.py`는 꼭짓점 하나가 둥근 모서리의 원에서 5e-4 mm 떨어진 작은 쐐기를 공기 상자에 넣고, 부품과 공기가 함께 쓰는 모서리의 표본이 한 벌인지 봅니다. PLC의 어떤 두 점도 1e-4 mm보다 가깝지 않아야 합니다. 쌍둥이 모서리가 한 줄을 갖기 전에는 두 설정 모두 그런 쌍을 남겼습니다(NIST STC-10 e2의 공기 상자에는 18쌍).
