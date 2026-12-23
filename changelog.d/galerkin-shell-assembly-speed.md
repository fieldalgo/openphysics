# Changed

## English

- `galerkin`: **the element stiffness of shells is assembled about fifteen times faster.** 5,184 triangles take 0.5 s on one thread instead of 7 s, with slightly less memory. Isotropic and laminated shells, their frequencies and buckling all gain; the method is unchanged. The element stiffness changes by rounding only (3e-16); solutions of thin shells amplify that, to at most 1e-9 in displacement and 7e-9 in rotation over the test cases, about as much as a random change of the stiffness in its last bit. The buckling of a cylinder with 20,864 triangles then takes 2 min 9 s. [Speed](docs/packages/galerkin/plate_shell_buckling.md#speed).

## 한국어

- `galerkin`: **쉘의 요소 강성 조립이 열다섯 배쯤 빨라졌습니다.** 삼각형 5,184개가 스레드 하나에서 7초가 아니라 0.5초에 끝나고, 메모리도 조금 덜 씁니다. 등방성 쉘과 적층 쉘, 그 고유진동수와 좌굴이 모두 빨라지며 방법은 그대로입니다. 요소 강성은 반올림만큼만(3e-16) 바뀝니다. 얇은 쉘의 해는 이 차이를 키워, 시험 전체에서 변위가 1e-9, 회전이 7e-9 안에서 달라집니다. 강성의 마지막 비트를 무작위로 바꿔도 비슷하게 달라집니다. 삼각형 20,864개인 원통의 좌굴은 이제 2분 9초가 걸립니다. [속도](packages/galerkin/plate_shell_buckling.md#속도).
