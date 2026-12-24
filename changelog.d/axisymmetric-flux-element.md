# Fixed

## English

- `galerkin`, `simcase`: **inductances and impedances of axisymmetric coils around iron are no longer far too low.** The linear element lost the flux of the core in the air around it, the more the larger the permeability: 18 % of the inductance of a long solenoid at `mu_r = 1000` with ten elements over the core's radius, 96 % at 1e5, without a word. The element now carries the flux through the sides of each triangle, and the error is 0.1 % whatever the permeability; of 200 random coils with iron rods 80 were more than 5 % off, now none is by more than 0.6 %. All axisymmetric magnetostatic, eddy-current and transient results change a little: without iron by 0.07 % or less in the shipped examples. Quadratic elements and planar solves do not change. [The element against the one before](docs/packages/galerkin/magnetostatics.md#the-element-against-the-one-before).

## 한국어

- `galerkin`, `simcase`: **철심을 둘러싼 축대칭 코일의 인덕턴스와 임피던스가 더는 크게 작지 않습니다.** 선형 요소가 철심 밖의 공기에서 철심의 자속을 잃었고, 투자율이 클수록 더 잃었습니다. 철심 반지름에 요소가 열 개인 긴 솔레노이드의 인덕턴스가 `mu_r = 1000`에서 18 %, 1e5에서 96 % 작았으며 아무 말도 없었습니다. 이제 요소가 삼각형의 변을 지나는 자속을 나르고, 오차는 투자율과 관계없이 0.1 %입니다. 철심이 든 코일 200개(무작위) 가운데 80개가 5 % 넘게 틀렸는데, 지금은 0.6 %를 넘는 것이 없습니다. 축대칭 정자기, 와전류, 과도 결과가 모두 조금 바뀝니다. 철심이 없는 배포 예제에서는 0.07 % 이하입니다. 2차 요소와 평면 풀이는 바뀌지 않습니다. [앞 요소와의 비교](packages/galerkin/magnetostatics.md#앞-요소와의-비교).
