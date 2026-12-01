# Fixed

## English

- `simcase`: **Studio's material preview refuses a wavelength written as a string that is not finite, answers a body of `null` in true words, and evaluates the material off the event loop.** `"inf"`, `"NaN"` or `"1e400"` as a wavelength became a float infinity or NaN, so `"inf"` answered 200 clipped to the material's data and `"NaN"` read *no data in [nan, 2e-06] m*. They are now 422 *Input should be a finite number*. A body of `null` answered *the request is not readable JSON:* with nothing after the colon. It is now 422 *Input should be a valid dictionary or instance of MaterialPreview*. The evaluation of up to 10,000 wavelengths runs in the threadpool again, so it no longer blocks other requests. A `point_count` of more than 15 digits is named by its length in the range refusal (*a number of 301 digits was asked*), not printed. [Studio routes](docs/packages/simcase/overview.md).

## 한국어

- `simcase`: **Studio의 재료 미리보기가 유한하지 않은 글로 쓴 파장을 거부하고, `null` 본문에 맞는 말로 답하며, 재료 계산을 이벤트 루프 밖에서 합니다.** 파장으로 쓴 `"inf"`, `"NaN"`, `"1e400"`이 float 무한대나 NaN이 되어, `"inf"`는 재료 데이터로 잘린 200을, `"NaN"`은 *no data in [nan, 2e-06] m*을 답했습니다. 이제 422 *Input should be a finite number*입니다. `null` 본문은 콜론 뒤에 아무것도 없는 *the request is not readable JSON:*을 답했는데, 이제 422 *Input should be a valid dictionary or instance of MaterialPreview*입니다. 최대 10,000개 파장의 계산은 다시 스레드 풀에서 돌므로 다른 요청을 막지 않습니다. 15자리를 넘는 `point_count`는 범위 거부에서 출력하지 않고 길이로 말합니다(*a number of 301 digits was asked*). [Studio 경로](packages/simcase/overview.md).
