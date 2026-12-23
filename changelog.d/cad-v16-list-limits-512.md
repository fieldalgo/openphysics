# Changed

## English

- `simcase`: **a CAD document of version 16 holds up to 512 commands and 512 body entries.** Studio's reader and the CAD worker's reader allow 512 commands in a part document and in each part definition of an assembly, and 512 entries in `bodies`, from version 16; a document of version 15 or earlier keeps 128, and the materials and interfaces lists keep 128 in every version. One more entry is refused with `CAD_SCHEMA` at the list, alike in both readers. The version is one constant in each reader (`CAD_LONG_LISTS_VERSION`, `LONG_LISTS_VERSION`). The support page now gives `CAD_SCHEMA` for these lists, as the readers do. [CAD document version 16](docs/packages/simcase/cad_document_v16.md), [CAD support](docs/packages/simcase/cad_support.md).

## 한국어

- `simcase`: **버전 16의 CAD 문서는 명령과 바디 항목을 512개까지 둡니다.** Studio의 읽기와 CAD 작업기의 읽기는 버전 16부터 부품 문서와 조립체의 부품 정의마다 명령 512개, `bodies`에 항목 512개를 받습니다. 버전 15 이하의 문서는 128개 그대로이고, 재료와 접촉면 목록은 모든 버전에서 128개입니다. 하나 더 있으면 두 읽기 모두 그 목록에서 `CAD_SCHEMA`로 거부합니다. 버전은 각 읽기에서 상수 하나입니다(`CAD_LONG_LISTS_VERSION`, `LONG_LISTS_VERSION`). 지원 페이지는 이제 읽기가 하듯 이 목록에 `CAD_SCHEMA`를 적습니다. [CAD 문서 버전 16](packages/simcase/cad_document_v16.md), [CAD 지원](packages/simcase/cad_support.md).
