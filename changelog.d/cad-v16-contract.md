# Added

## English

- `simcase`: **The CAD document version 16 contract, in English and Korean, and the CAD support page cover stage 8: imports, clean-up for analysis, regions and second-order elements.** Version 16 is implemented apart from two parts, the enclosure around an assembly and the import preview; second-order elements are built apart from the parts section 15 names. It stays within the pinned kernel: short edges and slivers are healed only at the kernel's tolerance, `merge_faces` waits for a later version, and mid-surfaces, wider virtual topology and parametric links are out of scope. Section 14 records each decided question and what each open one waits for. The support page says what `repair`, `defeature`, `enclosure` and `cavity` heal, remove or make, and which gaps `repair` leaves open. [CAD document version 16](docs/packages/simcase/cad_document_v16.md), [CAD support](docs/packages/simcase/cad_support.md).

## 한국어

- `simcase`: **영어와 한국어의 CAD 문서 버전 16 계약과 CAD 지원 페이지가 8단계, 곧 가져오기, 해석을 위한 정리, 영역, 2차 요소를 다룹니다.** 버전 16은 두 부분, 곧 조립체를 둘러싼 감싸기와 가져오기 미리보기를 빼고 구현되었습니다. 2차 요소는 15절이 이름 붙인 부분을 빼고 만들어졌습니다. 계약은 고정된 커널 안에 머뭅니다. 짧은 모서리와 가는 면은 커널의 허용오차에서만 고치고, `merge_faces`는 다음 버전으로 미루며, 중립면, 더 넓은 가상 위상, 매개변수 연결은 범위 밖입니다. 14절은 정해진 질문과, 열린 질문마다 무엇을 기다리는지 적습니다. 지원 페이지는 `repair`, `defeature`, `enclosure`, `cavity`가 무엇을 고치고 없애고 만드는지와 `repair`가 열어 두는 틈을 말합니다. [CAD 문서 버전 16](packages/simcase/cad_document_v16.md), [CAD 지원](packages/simcase/cad_support.md).
