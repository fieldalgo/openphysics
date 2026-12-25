# Fixed

## English

- CAD meshing: **two flat faces at one height are one plane, however their heights round.** Where planar faces normal to one axis share points and their heights lie within the distance points are welded at, every point now takes the first face's height. A plate with a pin through its hole, flush with the plate's top, had its top meshed as 22 fixed triangles at every size (the kernel put the two tops 7e-15 mm apart); it is now one flat face, and at h 4 mm the mesh has 6,543 tetrahedra with a worst mean ratio of 0.441, where it had 2,999 and 0.055. A model that meets this case may so get about twice as many elements as before (here 2.2 times); others mesh as before. A flat face that is still meshed as triangles (a tilted face whose points do not lie exactly in one plane) now gives a curved study an exact point on every edge inside it, so a condition beside it is no longer refused as unable to follow the geometry.

## 한국어

- CAD 메시: **같은 높이의 평평한 면 둘은 높이가 어떻게 반올림되든 한 평면입니다.** 한 축에 수직인 평면 면들이 점을 나누고 그 높이가 점을 합치는 거리 안에 있으면, 이제 모든 점이 첫 면의 높이를 갖습니다. 판의 구멍에 판 윗면과 높이가 같은 핀을 꽂은 모형은 윗면이 크기와 상관없이 고정된 삼각형 22개로 메시되었습니다(커널은 두 윗면을 7e-15 mm 떨어뜨려 둡니다). 이제는 평평한 면 하나이고, h 4 mm에서 메시는 사면체 6,543개, 가장 나쁜 평균비 0.441입니다. 전에는 2,999개와 0.055였습니다. 이 경우에 드는 모형은 그래서 요소가 전보다 두 배쯤 늘 수 있습니다(여기서는 2.2배). 다른 모형은 전과 같게 메시됩니다. 여전히 삼각형으로 메시되는 평평한 면(점이 정확히 한 평면에 놓이지 않는 기울어진 면)은 이제 곡면 연구에 그 안의 모든 변의 정확한 점을 주므로, 그 옆 면의 조건이 더는 형상을 따를 수 없다고 거부되지 않습니다.
