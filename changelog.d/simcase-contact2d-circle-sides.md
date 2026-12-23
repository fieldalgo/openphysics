# Added

## English

- `simcase`: **a `mechanics.contact2d` curved slave drawn with long facets warns.** A round elastic body is meshed from a polygon, and the contact pressure follows its straight facets (a half disk on a rigid line: 3.3 times the peak pressure with 32 sides, 1.37 with 128, against 1024). The summary now carries `W-CONTACT-CIRCLE-SIDES` when a straight run of the curved slave in the contact zone is longer than a quarter of the contact width, and the documentation shows `mesh.controls` `circle_segment_count` as the remedy. [Warnings](docs/packages/simcase/mechanics_contact2d.md).

## 한국어

- `simcase`: **긴 면으로 그린 `mechanics.contact2d`의 굽은 종속면에 경고를 냅니다.** 둥근 탄성체는 다각형으로 메시를 만들고, 접촉압은 그 곧은 면을 따릅니다(강체 직선 위의 반원판: 최고 압력이 변 1024개에 비해 32개에서 3.3배, 128개에서 1.37배). 이제 접촉 구역에서 굽은 종속면의 곧은 구간이 접촉 폭의 4분의 1보다 길면 요약에 `W-CONTACT-CIRCLE-SIDES`가 붙고, 문서에 해결책으로 `mesh.controls`의 `circle_segment_count`를 적었습니다. [경고](packages/simcase/mechanics_contact2d.md).
