# Added

## English

- Studio CAD: **two bodies that touch on free-form faces can be meshed when the two faces are the same surface**, as when a hole is cut with a copy of the part that stands in it, in a part or in an assembly. Before, every such pair was refused. The faces are measured: where they lie more than about 1e-8 mm apart, the run is refused with the distance in mm, never meshed with a gap. Files whose faces agree only to 1e-6 mm, as when written with few digits, are still refused. [Docs](docs/packages/simcase/cad_document_v16.md#63-shared-faces).

## 한국어

- Studio CAD: **자유 곡면으로 닿는 두 바디도 두 면이 같은 곡면이면 메시로 만들 수 있습니다.** 구멍에 서 있는 부품의 사본으로 그 구멍을 파낸 경우가 그러하며, 부품과 조립체에서 모두 됩니다. 전에는 이런 짝을 모두 거부했습니다. 두 면을 재어 약 1e-8 mm보다 떨어져 있으면 mm 거리를 알려 주고 거부하며, 틈이 있는 채로 메시를 만들지 않습니다. 적은 자릿수로 쓴 파일처럼 면이 1e-6 mm까지만 맞으면 여전히 거부합니다. [문서](packages/simcase/cad_document_v16.md#63-함께-쓰는-면).
