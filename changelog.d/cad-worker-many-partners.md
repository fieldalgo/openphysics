# Changed

## English

- CAD worker: **meshing a board with many packages takes much less time.** From 64 bodies on one body, those apart from one another now cut it in one operation instead of one after another. A board with 400 imported packages is prepared for meshing in about 12 s instead of 38 s. The contact areas and the surface mesh are the same; only a curved contact's triangles can be listed in another order. Bodies that touch one another are still cut one after another. [Docs](docs/packages/simcase/cad_document_v16.md#63-shared-faces).

## 한국어

- CAD 작업기: **부품이 많은 기판의 메시 준비가 훨씬 빨라집니다.** 한 바디에 64개 이상의 바디가 닿으면, 서로 떨어져 있는 것들이 하나씩이 아니라 한 번의 연산으로 그 바디를 자릅니다. 가져온 부품 400개가 놓인 기판의 메시 준비가 약 38초에서 12초로 줄었습니다. 접촉 넓이와 표면 메시는 같고, 휘어진 접촉의 삼각형 순서만 달라질 수 있습니다. 서로 닿는 바디들은 여전히 하나씩 차례로 자릅니다. [문서](packages/simcase/cad_document_v16.md#63-함께-쓰는-면).
