# Added

## English

- CAD worker (stage 8d): **the `enclosure` and `cavity` commands of contract version 16 section 6 replay.** An enclosure is a new body: the kernel's box, cylinder or sphere on the exact bounding box of the bodies of `around` (`"all"`: every body made before it), with the margin in the document unit beyond it (per axis for a box, radial and axial for a cylinder about `axis`, beyond the sphere through the box's corners), and with those bodies cut from it unless `subtract` is false. Its outer faces are `<enclosure>/x_low` … `z_high`, `side`/`low`/`high` or `surface`; the faces the cut leaves lie on the enclosed bodies and carry no reference of their own. A cavity is a new body filling void `void` (the first by default) of body `from`, its faces `<cavity>/wall/<n>`, n the face of `from` it lies on. Every body's reply entry gives its number of voids, `voids`.
  - Measured against closed forms on a 10 mm cube: box, per-axis box, cylinder about x, y and z, and sphere enclosures within 1e-12 in volume and 1e-9 in face area; the void of a 20 mm box less a centred 10 mm cube 1000 mm³. The cube and its enclosure share six faces as a version 6 contact (600 mm²) and mesh together. Refusals: `CAD_CAVITY` `none` and `void`, `CAD_ENCLOSURE` `kernel` and `invalid`.

## 한국어

- CAD 작업기(8d단계): **계약 버전 16 6절의 `enclosure`와 `cavity` 명령을 재생합니다.** enclosure는 새 바디입니다. `around`의 바디들(`"all"`이면 그 앞에 만든 모든 바디)의 정확한 경계 상자에 커널의 상자·원기둥·구를 만들고, 문서 단위의 여유를 그 밖으로 더합니다(상자는 축마다, 원기둥은 `axis` 둘레의 반지름 방향과 축 방향, 구는 상자 꼭짓점을 지나는 구 밖으로). `subtract`가 false가 아니면 그 바디들을 잘라 냅니다. 바깥 면은 `<enclosure>/x_low` … `z_high`, `side`/`low`/`high` 또는 `surface`이고, 잘라 낸 자리에 남은 면은 감싼 바디의 면 위에 놓이며 자기 참조를 갖지 않습니다. cavity는 바디 `from`의 빈 공간 `void`(기본은 첫째)를 채우는 새 바디이고, 면은 `<cavity>/wall/<n>`이며 n은 그 면이 놓인 `from`의 면 번호입니다. 모든 바디의 응답 항목은 빈 공간 수 `voids`를 줍니다.
  - 10 mm 정육면체에서 닫힌 식과 비교했습니다. 상자, 축별 상자, x·y·z축 원기둥, 구 enclosure가 부피 1e-12, 면 넓이 1e-9 안에서 맞고, 20 mm 상자에서 가운데 10 mm 정육면체를 뺀 빈 공간은 1000 mm³입니다. 정육면체와 enclosure는 여섯 면을 버전 6 접촉(600 mm²)으로 공유하고 함께 메시됩니다. 거부: `CAD_CAVITY` `none`·`void`, `CAD_ENCLOSURE` `kernel`·`invalid`.
