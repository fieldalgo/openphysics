# Added

## English

- simcase: **Studio's CAD runs treat a pair in `contact` by study kind.** The heat, electric and Joule runs solve it as bonded, with no contact resistance, and their records are those of the pair bonded, naming the state `bonded`; a `modes` study solves it as separated. A `thermo_structural` study that solves such a pair is refused with `CAD_STRUCTURE` `contact_kind` before any solve, and a `structural` one with `contact_not_built` until the contact solve is built; a study whose `bodies` leave out a body of the pair runs. Documents without a `contact` entry run as before, bit for bit. See [the CAD document v17 page](docs/packages/simcase/cad_document_v17.md).

## 한국어

- simcase: **Studio의 CAD 실행은 `contact` 짝을 스터디 종류에 따라 다룹니다.** 열, 전기, 줄 실행은 그것을 접촉 저항 없이 접합된 것으로 풀고, 그 기록은 짝이 접합일 때의 것이며 상태를 `bonded`로 적습니다. `modes` 스터디는 그것을 떨어진 것으로 풉니다. 그런 짝을 푸는 `thermo_structural` 스터디는 어떤 풀이보다 앞서 `CAD_STRUCTURE` `contact_kind`로, `structural` 스터디는 접촉 풀이가 만들어질 때까지 `contact_not_built`로 거절하며, `bodies`가 짝의 한 바디를 빼는 스터디는 돕니다. `contact` 항목이 없는 문서는 전과 비트까지 같게 돕니다. [CAD 문서 v17 쪽](packages/simcase/cad_document_v17.md)을 보십시오.
