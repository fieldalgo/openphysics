# Added

## English

- Five coupled problems with published answers, as multiphysics documents to run and change: a conductor with a neck, a rod that its current heats, a heated tube with water, a tube under the pressure of its water and a water-cooled conductor whose resistance follows its temperature. `python examples/simcase/coupled_problems.py` prints each beside its source, and `python -m simcase example coupled_heated_tube` writes one. Two registered criteria are not met. The Nusselt number of the water-cooled conductor is 5.7 % off the table, because its nickel wall carries heat along the duct; our own finite volumes agree with the document within 0.4 %. And for seven values the change from mesh to mesh does not fall every time. See [coupled problems with published answers](docs/packages/simcase/coupled_problems.md).

## 한국어

- 답이 공개된 연결 문제 다섯 개를 돌리고 고쳐 쓸 수 있는 다중물리 문서로 넣었습니다: 목이 가는 도체, 전류가 데우는 막대, 물이 흐르는 데운 관, 물의 압력을 받는 관, 저항이 온도를 따르는 물로 식힌 도체입니다. `python examples/simcase/coupled_problems.py`가 저마다 출처의 값과 나란히 출력하고, `python -m simcase example coupled_heated_tube`가 문서 하나를 씁니다. 등록한 기준 둘을 충족하지 못했습니다. 물로 식힌 도체의 누셀트 수는 표에서 5.7 % 벗어나는데, 니켈 벽이 관을 따라 열을 나르기 때문입니다. 따로 짠 유한체적 풀이와는 0.4 % 안에서 맞습니다. 그리고 일곱 값에서 메시 사이의 변화가 매번 줄지는 않습니다. [답이 공개된 연결 문제](packages/simcase/coupled_problems.md)를 보십시오.
