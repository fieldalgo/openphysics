# Changed

## English

- CAD worker: **the first replay after a listing no longer judges an acceptable solid again.** A listing that finds a solid acceptable (contract v16 section 4.9) keeps its tests in the import cache, where an import of that solid under `accept` looks for them, for an import with or without a following repair. The name of that entry holds the kernel's revision, the worker's own sources, the text's SHA-256, the solid's item and occurrence, how it is read and `accept`, so no other import reads it. The import then answers from it as it does on a second replay, byte for byte the reply with no cache. On the NIST parts STC-07 AP242 e3, CTC-02 AP203 and CTC-04 `rd`, the first replay after the listing took 2.4 to 2.9 s instead of 15 to 23 s.

## 한국어

- CAD 작업기: **목록 뒤 첫 재생이 받아들일 수 있는 솔리드를 다시 판정하지 않습니다.** 목록이 솔리드를 받아들일 수 있다고 판정하면(계약 v16 §4.9), 그 시험들을 가져오기 캐시 안의, 그 솔리드를 `accept`로 가져올 때 찾는 자리에 남깁니다. 뒤에 수리가 따르든 아니든 둘 다 남깁니다. 그 항목의 이름에는 커널 리비전, 작업기 소스, 텍스트의 SHA-256, 솔리드의 item과 occurrence, 읽는 방식, `accept`가 들어 있어 다른 가져오기는 읽지 않습니다. 가져오기는 둘째 재생 때처럼 그 항목으로 답하고, 그 답은 캐시 없는 답과 바이트까지 같습니다. NIST 부품 STC-07 AP242 e3, CTC-02 AP203, CTC-04 `rd`에서 목록 뒤 첫 재생이 15–23초에서 2.4–2.9초가 되었습니다.
