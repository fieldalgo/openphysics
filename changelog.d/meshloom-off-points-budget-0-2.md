# Changed

## English

- meshloom: **points placed clear of unsplit subfacets number at most 0.2 of the boundary points, down from half.** The most any of the 211 part-corpus and cone settings uses is 0.139, so their meshes are unchanged. A prism set (G1-P seed 33) used 0.47 of its boundary points under the old bound and took 13 s to mesh. It now uses 361 such points instead of 855 and takes 5.4 s. [meshloom overview](docs/packages/meshloom/overview.md).

## 한국어

- meshloom: **나누지 않는 subfacet을 비켜 놓는 점은 경계 점 수의 절반이 아니라 0.2배를 넘지 않습니다.** 부품 코퍼스·원뿔 설정 211개 중 가장 많이 쓰는 경우도 0.139라서 그 메시는 그대로입니다. 프리즘 묶음(G1-P seed 33)은 전 한도에서 경계 점의 0.47을 쓰며 메시에 13초가 걸렸습니다. 이제 그런 점을 855개 대신 361개 쓰고 5.4초가 걸립니다. [meshloom 개요](packages/meshloom/overview.md).
