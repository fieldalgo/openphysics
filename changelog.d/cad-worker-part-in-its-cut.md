# Changed

## English

- Studio CAD: **a part wholly inside a block cut with the part's own copy is prepared for meshing much sooner.** The worker no longer asks the geometry kernel where the two touch, when the copy is the same solid to the last bit and nothing has changed since the cut. NIST FTC-07 (269 faces): 23 s instead of 48 s before the mesher. The mesh is the same. Two parts the kernel could not follow, NIST CTC-02 (AP203 and AP242 edition 2), are now prepared too, but may take longer than the time limit. [Docs](docs/packages/simcase/cad_document_v16.md#63-shared-faces).

## 한국어

- Studio CAD: **부품의 사본으로 파낸 블록 안에 그 부품이 온전히 들어 있으면 메시 준비가 훨씬 빨라집니다.** 사본이 마지막 비트까지 같은 솔리드이고 자른 뒤로 바뀐 것이 없으면, 두 바디가 어디서 닿는지 형상 커널에 묻지 않습니다. NIST FTC-07(면 269개)은 메셔 앞까지 48초에서 23초로 줄었습니다. 메시는 같습니다. 커널이 따라가지 못하던 두 부품, NIST CTC-02(AP203과 AP242 2판)도 이제 준비되지만 시간 한도를 넘을 수 있습니다. [문서](packages/simcase/cad_document_v16.md#63-함께-쓰는-면).
