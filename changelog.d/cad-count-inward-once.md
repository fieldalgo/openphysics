# Changed

## English

- Studio CAD: **the count before meshing finds each face's inner side in one search.** It asked for every face whether a point behind it lies in the body, from all of the body's triangles, 8 to 22 s on NIST CTC-02 (663 faces, 178,380 triangles). One tree of boxes now serves every face, in 1 s. Counts, refusals and meshes are the same.

## 한국어

- Studio CAD: **메시 전의 셈이 각 면의 안쪽을 한 번의 탐색으로 찾습니다.** 지금까지는 면마다 그 뒤의 점이 물체 안에 있는지를 물체의 모든 삼각형으로 물었고, NIST CTC-02(면 663개, 삼각형 178,380개)에서 8~22초가 들었습니다. 이제 상자 나무 하나가 모든 면에 쓰여 1초에 끝납니다. 센 수, 거부, 메시는 같습니다.
