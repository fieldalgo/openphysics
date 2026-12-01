# Fixed

## English

- `simcase`: **A `physics` object without an entry, and a physics entry without `type`, are refused by name.** An empty `physics` was refused in the words of the one-physics rule ("this document declares 0 physics (); solving more than one …"); it is `E-KEY-MISSING` at `physics`, "the document needs physics", as an absent one is. An entry without `type` was read as `em.modes2d`: every key of it was reported as unknown, or, with no key, it was refused for whatever that kind missed elsewhere or raised `KeyError: 'formulation'` (Studio's `/api/validate` answered 500); it is `E-KEY-MISSING` at `physics.<name>.type`, naming the types this release reads. No such document was read before.

## 한국어

- `simcase`: **항목이 없는 `physics` 객체와 `type`이 없는 physics 항목은 이름을 들어 거부됩니다.** 빈 `physics`는 물리 하나 규칙의 문구("this document declares 0 physics (); solving more than one …")로 거부되었는데, 이제 `physics`가 없을 때처럼 `physics`에서 `E-KEY-MISSING` "the document needs physics"입니다. `type`이 없는 항목은 `em.modes2d`로 읽혀서 그 항목의 모든 키가 알 수 없는 키로 보고되거나, 키가 없으면 그 종류가 다른 곳에서 빠졌다고 보는 것으로 거부되거나 `KeyError: 'formulation'`을 냈습니다(Studio의 `/api/validate`는 500으로 답했습니다). 이제 `physics.<name>.type`에서 `E-KEY-MISSING`이며 이 릴리스가 읽는 타입을 알려 줍니다. 이런 문서는 이전에도 읽히지 않았습니다.
