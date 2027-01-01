# Added

## English

- simcase: **A contact solve's memory is counted before it factors.** A structural study with a pair in contact at order 1 counts its factor on the mesh with each pair's two sides joined, as the modes count does, and adds 11.0 bytes per entry to what the run holds; a count over the memory limit is refused with `CAD_STRUCTURE` `contact_memory` and nothing is factored. The figure was measured on whole runs up to 626 million entries (`tests/simcase/data/cad_memory_contact.json`) and sits under every one of them. See [the CAD document v17 page](docs/packages/simcase/cad_document_v17.md).

## 한국어

- simcase: **접촉 풀이의 메모리를 분해하기 전에 셉니다.** 1차에서 접촉 짝이 있는 구조 스터디는 고유진동 셈처럼 짝마다 두 쪽을 합친 메시에서 그 인수를 세고, 실행이 지닌 것에 항목마다 11.0바이트를 더합니다. 메모리 한도를 넘는 셈은 `CAD_STRUCTURE` `contact_memory`로 거절하며 아무것도 분해하지 않습니다. 이 수치는 항목 6억 2,600만까지의 전체 실행에서 재었고(`tests/simcase/data/cad_memory_contact.json`) 그 모두보다 작습니다. [CAD 문서 v17 쪽](packages/simcase/cad_document_v17.md)을 보십시오.
