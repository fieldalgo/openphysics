# Changed

## English

- meshloom: **the points placed clear of unsplit subfacets now number at most half the boundary's points (input, segment and facet points), not half the other points.** On one geometry-engine prism set (G1-P seed 33) those points and the refinement they called for fed each other: the old bound grew with the volume points, and meshing ran for over ten minutes where the kernel before the points took 1.4 s. With the new bound it takes 12 s. The bound binds on none of the 211 part-corpus and cone settings or the 35 G-RP2 meshes, whose meshes are unchanged.

## 한국어

- meshloom: **나누지 않는 subfacet을 비켜 놓는 점의 수는 이제 다른 점 수의 절반이 아니라 경계 점 수(입력, 선분, facet 점)의 절반을 넘지 않습니다.** 형상 엔진의 프리즘 묶음 하나(G1-P seed 33)에서는 그 점과 그 점이 부른 세분이 서로를 키웠습니다. 예전 한도는 부피 점과 함께 커졌고, 그 점이 생기기 전 커널이 1.4초에 끝내던 메시가 10분 넘게 걸렸습니다. 새 한도로는 12초입니다. 부품 코퍼스·원뿔 설정 211개와 G-RP2 메시 35개에서는 한도가 걸리지 않고 메시도 바뀌지 않습니다.
