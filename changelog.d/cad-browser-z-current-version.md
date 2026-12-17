# Fixed

## English

- Studio's local browser check of CAD editing (`tools/studio_browser/cad_browser.mjs`): **scenarios Z and TB build their model at Studio's current document version.** Since version 15 became current (2e696d9e6), they built a version 14 model, which Studio's editing operations refuse. Z stopped with an exception before AS, TB, TJ, TS and L ran, and TB read "This CAD document version is not supported." in place of the table refusal it checks. Both now take `CAD_DOCUMENT_VERSION`; no expected value changes. [Development guide](docs/development.md).

## 한국어

- Studio의 CAD 편집 로컬 브라우저 점검(`tools/studio_browser/cad_browser.mjs`): **시나리오 Z와 TB가 Studio의 현재 문서 버전으로 모델을 만듭니다.** 버전 15가 현재 버전이 된 뒤(2e696d9e6) 두 시나리오는 버전 14 모델을 만들었고, Studio의 편집 연산은 이를 거부했습니다. Z는 예외로 멈춰 AS, TB, TJ, TS, L이 돌지 않았고, TB는 검사하려던 표 거부 문구 대신 "This CAD document version is not supported."를 읽었습니다. 이제 둘 다 `CAD_DOCUMENT_VERSION`을 씁니다. 기대값은 바뀌지 않습니다. [개발 안내](development.md).
