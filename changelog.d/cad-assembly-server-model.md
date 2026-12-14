# Added

## English

- Studio CAD (CAD document version 13, draft): the server's model of an assembly. It counts the limits from the document in the order instances (1 to 64), part definitions (32) and bodies over all instances (256), refusing with `CAD_ASSEMBLY_LIMIT`. Each instance body gets its effective body entry: a part definition's default, overridden field by field by the instance's own. Records list their `instances`. Not yet used by the routes.

## 한국어

- Studio CAD(CAD 문서 버전 13 초안): 서버의 조립체 모형을 추가했습니다. 문서에서 인스턴스(1~64), 부품 정의(32), 전체 바디(256) 순서로 한도를 세어 `CAD_ASSEMBLY_LIMIT`로 거부합니다. 인스턴스 바디마다 유효한 바디 항목을 정합니다(부품 정의의 기본값을 인스턴스 항목이 필드별로 덮어씀). 기록에는 `instances`를 적습니다. 아직 경로에서 쓰이지는 않습니다.
