# Changed

## English

- `simcase` Studio CAD: **a coupled thermoelastic run solves every later structure with its kept factorization at once**, without iterating first and unasked. `simcase.LinearElastic3D` takes `reuse_factorization`. Coupled runs of NIST CTC-05 at D/6 take 87 s instead of 371 s and CTC-03 127 s instead of 815 s, with every saved field the same to the bit and the same peak memory. [CAD document version 16 section 25](docs/packages/simcase/cad_document_v16.md).

## 한국어

- `simcase` Studio CAD: **연성 열탄성 실행은 이후의 구조를 모두 간직한 인수분해로 곧바로 풉니다.** 먼저 반복하지 않고 묻지도 않습니다. `simcase.LinearElastic3D`가 `reuse_factorization`을 받습니다. NIST CTC-05의 D/6 연성 실행은 371초 대신 87초, CTC-03은 815초 대신 127초 걸리며, 저장된 장은 모두 비트까지 같고 정점 메모리도 같습니다. [CAD 문서 버전 16 25절](packages/simcase/cad_document_v16.md).
