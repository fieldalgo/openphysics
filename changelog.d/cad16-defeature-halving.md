# Changed

## English

- CAD document v16's `defeature` removes the groups by halving where the kernel refuses them together, so the result depends only on the body and the sizes; touching blends are one group; groups that leave pieces or an invalid body are listed in the `kernel` refusal's `failed`; the time budget follows the request's limit, and a refusal with `complete: false` is never stored or reused.

## 한국어

- CAD 문서 v16의 `defeature`는 커널이 함께 지우기를 거부하면 묶음을 반으로 나누어 지우므로 결과는 바디와 크기에만 달립니다. 닿는 블렌드는 한 묶음이며, 조각이나 유효하지 않은 바디를 남기는 묶음은 `kernel` 거부의 `failed`에 적힙니다. 시간 예산은 요청의 한도를 따르고, `complete: false`인 거부는 저장하거나 다시 쓰지 않습니다.
