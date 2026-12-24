# Changed

## English

- Studio CAD: **another mesh size on the same model no longer replays it.** What the CAD worker makes before it samples the faces (the bodies, measures, contacts and the points the sampling starts from) does not depend on the size and is now kept in the import cache; a request at another size, curve tolerance or size of a face starts from it. On NIST STC-07 inside a block a second size takes 6 s instead of 50 s, on CTC-02 inside a block 19 s instead of 80 s, on STC-07 alone 7 s instead of 13 s. Replies are the same to the byte. [Version 16 section 10](docs/packages/simcase/cad_document_v16.md).

## 한국어

- Studio CAD: **같은 모델을 다른 메시 크기로 물어도 다시 재생하지 않습니다.** CAD 작업기가 면을 샘플링하기 전에 만드는 것(물체, 측정값, 접촉, 샘플링이 출발하는 점)은 크기에 기대지 않으므로 이제 가져오기 캐시에 간직하고, 크기나 곡선 허용오차, 면의 크기만 다른 요청은 거기서 시작합니다. 블록 안에 넣은 NIST STC-07에서 두 번째 크기는 50초 대신 6초, 블록 안의 CTC-02는 80초 대신 19초, STC-07만은 13초 대신 7초 걸립니다. 응답은 바이트까지 같습니다. [버전 16 10절](packages/simcase/cad_document_v16.md).
