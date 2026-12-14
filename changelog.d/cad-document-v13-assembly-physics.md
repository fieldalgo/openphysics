# Added

## English

- `simcase`: **Studio sets body settings and changes the length unit of a CAD document version 13 assembly.** `setBodySettings` takes instance bodies (`<instance>:<body>`) and part-level defaults (`<part definition>:<body>`). New entries come after the existing ones, defaults first and then instance bodies, each in body order. `liveBodies` gives an assembly's qualified instance bodies, and interface pairs are written in that order. `changeCadUnit` scales every part definition's lengths, the instances' translations and the `mate` offsets, together with the body, condition and sweep lengths it already converted. The notices of the assembly operations can also be read with `cadOperationNotice`. [CAD document version 13](docs/packages/simcase/cad_document_v13.md).

## 한국어

- `simcase`: **Studio가 CAD 문서 버전 13 조립체의 바디 설정을 정하고 길이 단위를 바꿉니다.** `setBodySettings`는 인스턴스 바디(`<instance>:<body>`)와 부품 수준 기본값(`<part definition>:<body>`)을 받습니다. 새 항목은 기존 항목 뒤에 기본값, 인스턴스 바디 순으로, 각각 바디 순서대로 붙습니다. `liveBodies`는 조립체의 한정한 인스턴스 바디를 주며, 계면 쌍도 그 순서로 씁니다. `changeCadUnit`은 이미 바꾸던 바디, 조건, 훑기의 길이와 함께 모든 부품 정의의 길이, 인스턴스의 평행이동, `mate` 간격을 바꿉니다. 조립체 연산의 알림은 `cadOperationNotice`로도 읽힙니다. [CAD 문서 버전 13](packages/simcase/cad_document_v13.md).
