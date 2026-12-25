# Changed

## English

- CAD worker: **a list over its limit says its length and the limit, as Studio's reader does.** A list whose limit is 16 or more (conditions, a fillet's edges, a shell's open faces, studies and the like) is refused with `CAD_SCHEMA` at its path and `params` `{count, limit}`; a short fixed list (a pair, a vector) is refused as before. A client that sends a document to the server without Studio now gets both numbers too. [CAD document version 16 section 7](docs/packages/simcase/cad_document_v16.md).

## 한국어

- CAD 작업기: **한도를 넘은 목록은 Studio의 읽개처럼 그 길이와 한도를 말합니다.** 한도가 16 이상인 목록(조건, 필렛의 모서리, 셸의 연 면, 연구 같은 것)은 그 경로에서 `CAD_SCHEMA`와 `params` `{count, limit}`로 거부되고, 길이가 정해진 짧은 목록(짝, 벡터)은 전처럼 거부됩니다. Studio 없이 서버에 문서를 보내는 고객도 이제 두 수를 받습니다. [CAD 문서 버전 16 7절](packages/simcase/cad_document_v16.md).
