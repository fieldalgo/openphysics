# Fixed

## English

- CAD meshing: **a sphere cap bounded by one circle whose pole lies inside it now meshes on the sphere's lattice**, with rows down to that pole and the pole itself a sample. Such a cap comes from an imported sphere whose own axis is not the circle's (the public NIST FTC-06 face 351: a hemisphere whose sphere axis lies in the cut plane): it had no seam to the pole, so the lattice laid no rows and the face was refused `surface` or failed the angle check. The pole inside the face is the one of the circle's axis where the kernel gives the face a normal; faces with a pole on their boundary are sampled as before. Hemispheres and a 4 mm-offset cap of radius 12.7 mm, with the sphere's axis along the circle's normal, in the cut plane or tilted 30 degrees, mesh to within 3e-3 of the closed-form volume at h 1 mm, the error falling about four times as h halves.

## 한국어

- CAD 메시: **원 하나로 둘러싸이고 극이 안쪽에 있는 구 캡을 이제 구의 격자로 메시합니다.** 행은 그 극까지 내려가고 극 자체가 표본 하나입니다. 이런 캡은 구 자신의 축이 원의 축과 다른 가져온 구에서 나옵니다(공개 NIST FTC-06 면 351: 구 축이 자른 평면 안에 있는 반구). 극까지 가는 이음매가 없어서 격자에 행이 놓이지 않았고, 면은 `surface`로 거부되거나 각도 검사에 걸렸습니다. 면 안의 극은 원의 축의 두 극 가운데 커널이 면의 법선을 주는 쪽입니다. 극이 경계에 있는 면은 전처럼 표본을 뜹니다. 반지름 12.7 mm의 반구와 4 mm 떨어진 캡은, 구의 축이 원의 법선을 따르든 자른 평면 안에 있든 30도 기울든, h 1 mm에서 닫힌 식 부피의 3e-3 안으로 메시되며 h를 반으로 줄이면 오차가 약 4배 줄어듭니다.
