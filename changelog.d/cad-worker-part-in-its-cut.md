# Changed

## English

- Studio CAD: **a part wholly inside a block cut with the part's own copy is prepared for meshing much sooner.** The worker no longer asks the geometry kernel where the two touch, when the copy is the same solid to the last bit and nothing has changed since the cut. NIST FTC-07 (269 faces): 23 s instead of 48 s before the mesher. The mesh is the same. A part that reaches out of the block, or is flush with one of its faces, takes as long as before. [Docs](docs/packages/simcase/cad_document_v16.md#63-shared-faces).

## 한국어

- Studio CAD: **부품의 사본으로 파낸 블록 안에 그 부품이 온전히 들어 있으면 메시 준비가 훨씬 빨라집니다.** 사본이 마지막 비트까지 같은 솔리드이고 자른 뒤로 바뀐 것이 없으면, 두 바디가 어디서 닿는지 형상 커널에 묻지 않습니다. NIST FTC-07(면 269개)은 메셔 앞까지 48초에서 23초로 줄었습니다. 메시는 같습니다. 블록 밖으로 나오거나 블록의 면과 나란히 끝나는 부품은 전과 같은 시간이 걸립니다. [문서](packages/simcase/cad_document_v16.md#63-함께-쓰는-면).
