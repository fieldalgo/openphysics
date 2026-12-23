# Fixed

## English

- simcase: **a CAD worker reply without `protocol` or `kernel_commit` is refused `CAD_VERSION` `worker` with `null` for what is missing** (CAD document version 16 section 10), on the replay, the upgrade and the STEP routes alike. Before, such a reply was refused `CAD_WORKER` with no `params`, and Studio could not say which worker to install. The message says "none" for a missing value.

## 한국어

- simcase: **`protocol`이나 `kernel_commit`이 없는 CAD 작업기 응답은 없는 값을 `null`로 둔 `CAD_VERSION` `worker`로 거부됩니다**(CAD 문서 버전 16 10절). 재생, 올리기, STEP 경로 모두 같습니다. 전에는 이런 응답이 `params` 없는 `CAD_WORKER`로 거부되어 Studio가 어떤 작업기를 설치할지 말할 수 없었습니다. 메시지는 없는 값을 "none"으로 적습니다.
