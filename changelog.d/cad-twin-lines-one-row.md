# Fixed

## English

- A straight edge that two bodies share, given by the kernel with the same points for both, is sampled again as one
  row when the two bodies' rows would not weld: each was graded at its ends from its neighbours' lengths at the time
  it was sampled, a neighbour sampled in between changed them, and the two rows, up to 3e-4 mm apart, made a needle
  triangle at each pair (a block cut by a copy of NIST STC-07 e3, the half below its middle: 107 triangles under 1
  degree, now 1). Twin edges whose rows weld keep their samples to the bit.
- **Some models now mesh differently.** Over 45 settings of public parts in an air box (12 models, 28 different
  outcomes): 14 that were refused (`Quality` `sliver`) now mesh, 8 that meshed mesh better (fewer elements of shape
  below 0.05, none below 1e-4 where there were up to 322, the same volume), 6 are refused as before and none is worse.
  Three of the 14 newly meshed keep very flat elements in the part (smallest shape 1.9e-14, 1.1e-17 and 2.3e-15; 109,
  232 and 139 below 1e-4). They are not refused: on two of them a structural run's largest stress sits in such an
  element and the record says so (version 16 section 22, `flat_maxima`); on the third it does not.

## 한국어

- 두 바디가 함께 쓰고 커널이 두 바디에 같은 점으로 준 곧은 모서리는, 두 바디의 줄이 합쳐지지 않을 때 한 줄로 다시
  나눕니다. 각 줄은 나눌 때의 이웃 길이로 끝의 등급을 정했는데, 그 사이에 나뉜 이웃이 길이를 바꾸어 두 줄이 최대
  3e-4 mm 어긋났고 점 쌍마다 바늘 삼각형이 생겼습니다(NIST STC-07 e3의 사본으로 자른 블록, 가운데 아래 반쪽: 1도
  미만 삼각형 107개가 이제 1개). 줄이 합쳐지는 쌍둥이 모서리는 점을 비트까지 그대로 둡니다.
- **메시가 달라지는 모델이 있습니다.** 공기 상자에 넣은 공개 부품의 설정 45개(모델 12개, 서로 다른 결과 28가지)에서:
  거부되던(`Quality` `sliver`) 14가지가 이제 메시되고, 메시되던 8가지는 더 나아지며(모양 0.05 아래 요소가 줄고, 많게는
  322개이던 1e-4 아래 요소가 0, 부피는 같음), 6가지는 전처럼 거부되고, 나빠지는 것은 없습니다. 새로 메시되는 14가지
  가운데 셋은 부품에 아주 납작한 요소가 남습니다(가장 작은 모양 1.9e-14, 1.1e-17, 2.3e-15; 1e-4 아래 109, 232,
  139개). 거부하지 않습니다: 그 가운데 둘은 구조 실행의 최대 응력이 그런 요소에 있어 기록이 그렇다고 알리고(버전 16
  22절, `flat_maxima`), 셋째는 그렇지 않습니다.
