# Fixed

## English

- `simcase`: **a transient study whose requested times hold a list is refused by name, not with a TypeError.** A tagged array may nest, so `"time": {"unit": "s", "values": [[0], [1]]}` was read, and `Document.from_dict` of a `thermal.transient2d` or `thermal.transient3d` document then raised a bare TypeError. Each entry that is not a single number is now refused at its index: *study.time.values[0]: a requested time is a single number, not a list* (`E-VALUE-FORM`).

## 한국어

- `simcase`: **요청 시각에 목록이 든 과도 연구를 TypeError가 아니라 이름으로 거부합니다.** 태그 배열은 겹칠 수 있으므로 `"time": {"unit": "s", "values": [[0], [1]]}`가 읽혔고, `thermal.transient2d`나 `thermal.transient3d` 문서의 `Document.from_dict`가 맨 TypeError를 냈습니다. 이제 숫자 하나가 아닌 항목을 그 색인에서 거부합니다: *study.time.values[0]: a requested time is a single number, not a list*(`E-VALUE-FORM`).
