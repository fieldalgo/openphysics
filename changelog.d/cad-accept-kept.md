# Changed

## English

- Studio CAD: **a solid imported with `accept` is judged once.** Each request on such a solid checked it, tried to repair it and compared its volumes again, 22 to 24 s of every request on NIST CTC-02 (AP203). The import cache now keeps the tests it was accepted with, under the text, the solid and the worker's own sources, and the next import takes the solid as read with them: a second replay of that part takes 2.7 s instead of 28 s. Replies are the same to the byte. [Version 7 section 4](docs/packages/simcase/cad_document_v7.md).

## 한국어

- Studio CAD: **`accept`로 가져온 솔리드를 한 번만 판정합니다.** 이런 솔리드에 대한 요청마다 다시 검사하고, 수리를 시도하고, 부피를 비교했으며, NIST CTC-02(AP203)에서는 요청마다 22~24초가 들었습니다. 이제 가져오기 캐시가 받아들인 시험을 텍스트, 솔리드, 작업기 자체의 소스를 키로 간직하고, 다음 가져오기는 읽은 그대로의 솔리드를 그 시험과 함께 씁니다. 이 부품의 두 번째 재생은 28초 대신 2.7초 걸립니다. 응답은 바이트까지 같습니다. [버전 7 4절](packages/simcase/cad_document_v7.md).
