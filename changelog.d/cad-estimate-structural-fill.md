# Changed

## English

- `simcase.studio`: **the advisory memory's structural direct term uses the fill measured on a cube (CAD document version 12 section 15, correction of stage 7d).** The structural fill becomes F = max(1.62 n^1.65, 0.94 n^1.733, 0.49 n^1.789). The slab's term is kept, so no estimate decreases. Before meshing, the direct term grows by 1.03 times at an estimated 5,000 tetrahedra, 1.09 at 10,000, 1.36 at 50,000 and 1.63 at 200,000. It passes version 12's structural value above about 3,840 tetrahedra instead of 4,790, so Studio's advice can newly show between those sizes. It refuses nothing. See [the CAD support page](docs/packages/simcase/cad_support.md#runs-and-their-limits).

## 한국어

- `simcase.studio`: **조언용 메모리의 구조 직접 경로 항이 정육면체에서 측정한 채움을 씁니다(CAD 문서 버전 12 15절, 7d단계 보정).** 구조 채움은 F = max(1.62 n^1.65, 0.94 n^1.733, 0.49 n^1.789)가 됩니다. 판의 항을 그대로 두므로 줄어드는 추정은 없습니다. 메시 전 직접 경로 항은 추정 사면체 5,000개에서 1.03배, 10,000개에서 1.09배, 50,000개에서 1.36배, 200,000개에서 1.63배 커집니다. 버전 12 구조 값을 넘는 지점이 사면체 약 4,790개에서 3,840개로 내려가므로, 그 사이 크기에서 Studio의 조언이 새로 보일 수 있습니다. 거부하는 것은 없습니다. [CAD 지원 범위](packages/simcase/cad_support.md#실행과-한도)를 보세요.
