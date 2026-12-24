# Changed

## English

- `simcase`: **a deep surface crack in bending is not to be judged by Newman and Raju's equation for bending.** For a crack depth of 0.6 and 0.8 of the thickness and a/c of 0.2 to 0.6 that equation lies, away from the surface, up to 6.5 % of the largest K below its authors' own finite elements, up to 16 % of the K at a place. `mechanics.crack3d` agrees with those within 3.6 % of the largest K; near the deepest point of a crack 0.8 of the thickness deep, where K is small, it is 8 % of the K there and more below them. The page says so with the numbers, and so does the `reason` of `published_comparison` where the load is not tension. [Numbers](docs/packages/simcase/mechanics_crack3d.md).

## 한국어

- `simcase`: **굽힘을 받는 깊은 표면 균열을 Newman–Raju의 굽힘 식으로 판정하지 마십시오.** 균열 깊이가 두께의 0.6배와 0.8배이고 a/c가 0.2–0.6이면, 이 식은 표면에서 떨어진 곳에서 저자들의 유한요소 결과보다 가장 큰 K의 6.5 %까지, 그 자리 K의 16 %까지 작습니다. `mechanics.crack3d`는 그 유한요소 결과와 가장 큰 K의 3.6 % 안으로 맞습니다. 다만 깊이가 두께의 0.8배인 균열의 가장 깊은 점 가까이에서는 K가 작아, 그 자리 K로는 8 % 넘게 작습니다. 문서에 수를 적었고, 하중이 인장이 아니면 `published_comparison`의 `reason`도 알립니다. [수치](packages/simcase/mechanics_crack3d.md).
