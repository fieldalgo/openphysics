# Added

## English

- `simcase`: **Studio reads and writes a structural study's acceleration (v16 section 19.1).** A structural or thermo-structural study of a version 16 model may hold `acceleration_m_s2`, three numbers in m/s², after its bodies and before its mesh settings; a zero vector is written as no key, and another study kind, an older model, the key out of order or a value that is not three finite numbers is refused. [CAD document version 16](docs/packages/simcase/cad_document_v16.md).

## 한국어

- `simcase`: **Studio가 구조 스터디의 가속도를 읽고 씁니다(버전 16 19.1절).** 버전 16 모델의 구조나 열-구조 스터디는 바디 다음, 메시 설정 앞에 `acceleration_m_s2`(m/s² 단위의 수 세 개)를 가질 수 있습니다. 영 벡터는 키 없이 쓰고, 다른 종류의 스터디, 이전 모델, 자리가 틀린 키, 유한한 수 세 개가 아닌 값은 거부합니다. [CAD 문서 버전 16](packages/simcase/cad_document_v16.md).
