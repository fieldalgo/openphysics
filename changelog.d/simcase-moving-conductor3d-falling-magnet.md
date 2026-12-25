# Added

## English

- `simcase`: **a magnet falling through a copper pipe** (`em.moving_conductor3d`), the measured demonstration of Lenz's law, with a script for the fall in time from the kind's drag. Registered checks, judged on a mesh of 203,295 edges: the predicted speed misses the measurement by −21.4, −14.4 and −5.7 % for 1, 2 and 3 magnets (gate 15 %, not met), and the drag is +3.4 to +7.0 % above a closed form (gate 5 %, not met), with no warning in any run; mesh convergence was not decidable (the finest mesh did not fit in 15 GB). The linearity of the drag and the time integration are met. One solve takes 9 to 13 minutes and 8.7 GB, above Studio's bound. [The validation](docs/packages/simcase/em_moving_conductor3d.md#a-magnet-falling-through-a-copper-pipe).

## 한국어

- `simcase`: **구리관 속을 떨어지는 자석**(`em.moving_conductor3d`). 렌츠 법칙을 잰 시연이며, 이 종류의 끌림힘으로 시간에 따른 낙하를 계산하는 스크립트가 함께 있습니다. 변 203,295개 메시에서 판정한 등록 검사: 예측 속력은 자석 1, 2, 3개에서 측정보다 −21.4, −14.4, −5.7 % 빗나가고(기준 15 %, 충족 못 함), 끌림힘은 닫힌 식보다 +3.4~+7.0 % 큽니다(기준 5 %, 충족 못 함). 어느 실행에서도 경고는 없었습니다. 메시 수렴은 판정할 수 없었습니다(가장 고운 메시가 15 GB에 들어가지 않음). 끌림힘의 선형성과 시간 적분은 충족합니다. 풀이 한 번에 9~13분, 8.7 GB가 들어 Studio의 상한을 넘습니다. [검증](packages/simcase/em_moving_conductor3d.md#구리관-속을-떨어지는-자석).
