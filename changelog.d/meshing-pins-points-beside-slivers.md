# Changed

## English

- tests: **three pinned values are recorded again for meshloom's points beside slivers.**
  - ES3-3's nested spheres have 3,685 and 9,916 nodes at h 0.1 and 0.07 m (were 3,701 and 9,899), and 25,882 at 0.05 m as before. The errors stay positive, the order is 2.36 and the finest error is 1.64e-3.
  - TR9 converges at relaxation 0.5 in 30 iterations (was 33).
  - Stress card 1 at 8 µm has 48,272 nodes (144,816 unknowns; was 48,276 and 144,828). The engine's bound in that test is set one unknown below, at 144,815.

## 한국어

- tests: **meshloom이 sliver 옆에 점을 넣게 된 뒤의 고정값 세 개를 다시 기록했습니다.**
  - ES3-3의 중첩 구는 h 0.1, 0.07 m에서 절점 3,685, 9,916개(예전 3,701, 9,899)이고, 0.05 m에서는 예전처럼 25,882개입니다. 오차는 여전히 양수이고 차수 2.36, 가장 고운 오차 1.64e-3입니다.
  - TR9는 relaxation 0.5에서 30번(예전 33번)에 수렴합니다.
  - 응력 카드 1의 8 µm 메시는 절점 48,272개(미지수 144,816개, 예전 48,276개와 144,828개)이고, 그 시험의 엔진 한계는 하나 아래인 144,815로 둡니다.
