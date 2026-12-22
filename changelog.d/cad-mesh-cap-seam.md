# Fixed

## English

- CAD worker: **a spherical cap whose seam runs to the pole is meshed.** The seam comes back at an angle 2 pi on, so a vertex on it reached the cap's plane at two positions a few bits apart, and the loop could not be joined (public STEP part NIST FTC-06, refused as `surface`). When a cap's loops cannot be joined as computed, each vertex now takes the position it first has; a cap that joins as computed is unchanged.

## 한국어

- CAD 작업기: **이음선이 극까지 가는 구면 캡을 메시합니다.** 이음선은 2 pi 뒤의 각으로 돌아오므로 그 위의 꼭짓점이 캡 평면에 몇 비트 다른 두 위치로 들어가 고리를 잇지 못했습니다(공개 STEP 부품 NIST FTC-06, `surface`로 거부). 이제 캡의 고리를 계산한 대로 잇지 못하면 각 꼭짓점을 처음 위치에 둡니다. 계산한 대로 잇는 캡은 바뀌지 않습니다.
