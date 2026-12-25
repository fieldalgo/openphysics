# Added

## English

- `galerkin`: **exterior acoustics by boundary elements warns of sides with one element across, and of few triangles on a round body.** A bar with three sides and no node inside them was up to 33 % off in radiated power without a word: 19 of 19 wrong answers on such thin bars were silent. Very thin bars with five sides are named too. The results do not change. A rigid sphere of 26 nodes was 21 % off, because its flat triangles leave out a quarter of the volume, and a moving round body is off by twice what is left out; draw it with more sides, splitting the flat faces does not help; ignore that warning if the body itself has flat faces. A few wrong answers remain silent, and the page says how many. [Wrong answers without a warning](docs/packages/galerkin/acoustics3d_boundary.md#wrong-answers-without-a-warning).

## 한국어

- `galerkin`: **경계요소법의 외부 음향이 요소가 한 줄뿐인 면과 삼각형이 적은 둥근 물체를 알립니다.** 면 안에 절점이 없는 세모 막대의 방사 파워가 말없이 33 %까지 틀렸고, 그런 얇은 막대의 틀린 답 19개가 모두 조용했습니다. 아주 얇은 다섯 각 막대도 알립니다. 결과는 바뀌지 않습니다. 절점 26개로 그린 강체 구는 평평한 삼각형이 부피의 4분의 1을 빠뜨려 21 % 틀렸고, 움직이는 둥근 물체는 빠진 부피의 두 배쯤 틀립니다. 평평한 면을 나누지 말고 더 많은 변으로 그리십시오. 물체 자체가 각져 있으면 이 경고는 무시하십시오. 경고 없이 틀리는 답이 조금 남으며, 몇 건인지 문서에 적었습니다. [경고 없이 틀린 답](packages/galerkin/acoustics3d_boundary.md#경고-없이-틀린-답).
