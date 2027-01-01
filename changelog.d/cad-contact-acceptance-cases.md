# Added

## English

- `simcase` tests: **the acceptance cases of frictionless contact between CAD bodies, registered before the solve.** CT1 to CT17 of contract version 17 section 11 (draft) as a corpus with fixtures, materials, mesh sizes, references and gates: closed forms for uniform stacks, two cantilevers that slide and a compound cylinder, statics for a tipping block, blocks held only through each other and a block between walls, bit-for-bit comparisons for the other study kinds (bonded in heat, electric and Joule, separated in modes, refused in thermo_structural), and an independent scikit-fem contact code with the contract's weighted gap on the same mesh for a partly lifting contact and an imported pair. The gates of the beam and cylinder cases come from their measured three-dimensional gap. Every case is registered and none is run yet. [CAD contact acceptance](docs/packages/simcase/cad_contact_acceptance.md).

## 한국어

- `simcase` 시험: **CAD 몸체 사이 마찰 없는 접촉의 수용 사례를 풀이보다 먼저 등록합니다.** 계약 버전 17 11절(초안)의 CT1–CT17을 고정물, 재료, 메시 크기, 기준값, 문턱을 갖춘 코퍼스로 적었습니다. 기준은 균일한 쌓음, 미끄러지는 두 외팔보, 복합 원통의 닫힌 식, 기우는 블록, 서로를 통해서만 잡힌 블록, 벽 사이 블록의 정역학, 다른 스터디 종류의 비트 단위 비교(열·전기·줄은 붙은 짝, 고유진동은 떨어진 짝, thermo_structural은 거절), 그리고 일부가 들리는 접촉과 가져온 짝을 같은 메시에서 계약의 가중 간극으로 푸는 독립 scikit-fem 접촉 코드입니다. 보와 원통 사례의 문턱은 잰 3차원 차이에서 나왔습니다. 모든 사례는 등록 상태이고 아직 아무것도 돌리지 않습니다. [CAD 접촉 수용 기준](packages/simcase/cad_contact_acceptance.md).
