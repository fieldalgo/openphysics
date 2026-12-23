# Fixed

## English

- `simcase`: **a `mechanics.contact2d` pair that never pairs a slave node warns.** A master that never faces or overlaps its slave gave a contact force of zero as a solved run without a word; the summary now carries `W-CONTACT-NO-PAIRED` for that pair. [Warnings](docs/packages/simcase/mechanics_contact2d.md).

## 한국어

- `simcase`: **종속 절점을 하나도 짝짓지 못한 `mechanics.contact2d` 쌍에 경고를 냅니다.** 종속면을 마주 보지 않거나 겹치지 않는 주면이 경고 없이 접촉력 0을 풀이 결과로 냈습니다. 이제 요약에 그 쌍의 `W-CONTACT-NO-PAIRED`가 붙습니다. [경고](packages/simcase/mechanics_contact2d.md).
