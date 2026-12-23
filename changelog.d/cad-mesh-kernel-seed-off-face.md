# Fixed

## English

- CAD meshing: **a point of the kernel's face triangulation that lies off its trimmed face no longer starts the face's sampling.** Where a kernel triangle turns against the surface's normal, each of its corners that is not on an edge is checked against the trimmed face, and one that is off it is moved onto its nearest neighbour on the face; the triangles left without area are dropped. On the public NIST CTC-04 face 15243 (a sphere whose own pole is a vertex of the face) one such point lay 0.16 mm outside the face across an edge and folded a triangle, so the face was refused `surface`. Faces without such a triangle are sampled as before.

## 한국어

- CAD 메시: **커널의 면 삼각분할 가운데 다듬어진 면 밖에 놓인 점이 더 이상 면의 표본 뜨기를 시작하지 않습니다.** 커널 삼각형이 곡면의 법선과 반대로 돌면, 모서리 위에 있지 않은 그 꼭짓점마다 다듬어진 면 안인지 확인하고, 밖이면 면 위에 있는 가장 가까운 이웃으로 옮깁니다. 넓이가 없어진 삼각형은 버립니다. 공개 NIST CTC-04 면 15243(구 자신의 극이 면의 꼭짓점인 경우)에서는 이런 점 하나가 모서리 너머 면 밖 0.16 mm에 있어 삼각형을 접었고, 면이 `surface`로 거부되었습니다. 이런 삼각형이 없는 면은 전처럼 표본을 뜹니다.
