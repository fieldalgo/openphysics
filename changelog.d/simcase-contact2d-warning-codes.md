# Fixed

## English

- `simcase`: **the `mechanics.contact2d` run warnings are registered diagnostics.** `W-CONTACT-LARGE-SLIDING`, `W-CONTACT-NO-PAIRED` and `W-CONTACT-CIRCLE-SIDES` are now in physmat's code table and the document's diagnostics, so `openphysics run --strict` refuses them unless `physics.<name>.accept` acknowledges them. A refusal of one pair (a master behind the slave) is reported at `physics.<name>.contact.<pair>` under the pair's name, the redundant-constraints refusal names the document's pairs, and its two wordings are one. [Refusals and warnings](docs/packages/simcase/mechanics_contact2d.md).

## 한국어

- `simcase`: **`mechanics.contact2d` 실행 경고를 등록된 진단으로 합니다.** `W-CONTACT-LARGE-SLIDING`, `W-CONTACT-NO-PAIRED`, `W-CONTACT-CIRCLE-SIDES`가 이제 physmat의 코드 표와 문서의 진단에 들어가므로, `physics.<name>.accept`가 인정하지 않으면 `openphysics run --strict`가 거절합니다. 쌍 하나의 거절(slave 뒤에 있는 master)은 `physics.<name>.contact.<pair>`에서 쌍 이름으로 알리고, 중복 구속 거절은 문서의 쌍들을 밝히며, 그 두 문구를 하나로 합쳤습니다. [거절과 경고](packages/simcase/mechanics_contact2d.md).
