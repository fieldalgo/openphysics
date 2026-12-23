# Changed

## English

- `simcase`: **`simcase run --strict` counts a missed or coarse contact.** `W-CONTACT-MISSED` and `W-CONTACT-COARSE` of `mechanics.contact2d` and `mechanics.contact3d` exit 3 unless the physics entry's `accept` gives a reason; `mechanics.contact3d` takes `accept`. A 2D pair that never faces its master is reported once, as `W-CONTACT-NO-PAIRED`. No result changes. [Contact](docs/packages/simcase/mechanics_contact3d.md).

## 한국어

- `simcase`: **`simcase run --strict`가 놓친 접촉과 성긴 접촉을 셉니다.** `mechanics.contact2d`와 `mechanics.contact3d`의 `W-CONTACT-MISSED`와 `W-CONTACT-COARSE`는 물리 항목의 `accept`에 이유가 없으면 종료 코드 3으로 끝납니다. `mechanics.contact3d`가 `accept`를 받습니다. 주면을 한 번도 마주 보지 않는 2차원 쌍은 `W-CONTACT-NO-PAIRED`로 한 번만 알립니다. 결과는 바뀌지 않습니다. [접촉](packages/simcase/mechanics_contact3d.md).
