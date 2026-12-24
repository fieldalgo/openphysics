# Fixed

## English

- CAD meshing: **two flat faces at one height are one plane, however their heights round.** Where planar faces normal to one axis share points and their heights lie within the distance points are welded at, every point now takes the first face's height. A plate with a pin through its hole, flush with the plate's top, had its top meshed as 22 fixed triangles at every size (the kernel put the two tops 7e-15 mm apart); it is now one flat face, and at h 4 mm the mesh has 6,543 tetrahedra with a worst mean ratio of 0.441, where it had 2,999 and 0.055.

## 한국어

- CAD 메시: **같은 높이의 평평한 면 둘은 높이가 어떻게 반올림되든 한 평면입니다.** 한 축에 수직인 평면 면들이 점을 나누고 그 높이가 점을 합치는 거리 안에 있으면, 이제 모든 점이 첫 면의 높이를 갖습니다. 판의 구멍에 판 윗면과 높이가 같은 핀을 꽂은 모형은 윗면이 크기와 상관없이 고정된 삼각형 22개로 메시되었습니다(커널은 두 윗면을 7e-15 mm 떨어뜨려 둡니다). 이제는 평평한 면 하나이고, h 4 mm에서 메시는 사면체 6,543개, 가장 나쁜 평균비 0.441입니다. 전에는 2,999개와 0.055였습니다.
