# Fixed

## English

- `galerkin`: **a 3D J-integral tube whose r_in equals the first layer of elements at the front is accepted on every platform.** The size of that layer is a distance of node coordinates; where it rounded one ulp above r_in the tube was refused with "r_in lies inside the first layer of elements at the front, which reaches 0.2 m from it" for r_in = 0.2. The comparison now allows 1e-12 of the size for rounding, and the refusal prints the size to 12 digits.

## 한국어

- `galerkin`: **r_in이 균열 전선의 첫 요소 층과 같은 3D J 적분 관은 어느 플랫폼에서나 받아들입니다.** 그 층의 크기는 절점 좌표의 거리여서, r_in보다 한 ulp 크게 반올림된 곳에서는 r_in = 0.2인 관이 "r_in lies inside the first layer of elements at the front, which reaches 0.2 m from it"로 거부되었습니다. 이제 비교에 크기의 1e-12만큼 반올림 여유를 두고, 거부 메시지는 크기를 12자리로 적습니다.
