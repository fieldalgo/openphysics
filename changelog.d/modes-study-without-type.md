# Fixed

## English

- `simcase`: **an `em.modes2d` document whose study has no type is refused by name.** A study `{}`, or one without its `type`, raised a KeyError, and Studio's `/api/validate` and `/api/mesh` answered 500. It is now refused like a study of another type, *study.type: em.modes2d takes "single" or "sweep"*. A study that is not an object was already refused, and still is.

## 한국어

- `simcase`: **스터디에 유형이 없는 `em.modes2d` 문서를 이름으로 거부합니다.** 스터디가 `{}`이거나 `type`이 없으면 KeyError가 나서 Studio의 `/api/validate`와 `/api/mesh`가 500을 답했습니다. 이제 다른 유형의 스터디처럼 *study.type: em.modes2d takes "single" or "sweep"*로 거부합니다. 객체가 아닌 스터디는 예전에도 거부했고 지금도 거부합니다.
