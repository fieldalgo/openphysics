# Changed

## English

- `simcase`: **`fit(..., strict=True)` follows the general strict rule.** A model document (each curve's, with its `case`) that has a warning it does not acknowledge, or an assumed library datum, is refused with `E-FIT-STRICT` before the first run ("nothing was run"), as `run --strict` and `optimize --strict` do; a run that raises an unacknowledged warning still ends the fit there, now with "acknowledge it with accept in the model's physics entry". Before, a ν 0.495 cantilever whose own `W-MAGNITUDE` the document gives was run once before the refusal. Studio's fit page **Strict** checkbox says the same. [Parameter fitting](docs/packages/simcase/fit.md#the-result).

## 한국어

- `simcase`: **`fit(..., strict=True)`가 일반 strict 규칙을 따릅니다.** 인정하지 않은 경고나 가정한 라이브러리 자료가 있는 모델 문서(곡선마다 그 `case`를 적용한 문서)는 첫 실행 전에 `E-FIT-STRICT`로 거부합니다("nothing was run"). `run --strict`와 `optimize --strict`가 하는 대로입니다. 인정되지 않은 경고를 낸 실행은 여전히 거기서 맞춤을 끝내며, 이제 "acknowledge it with accept in the model's physics entry"라고 말합니다. 전에는 문서 자신이 `W-MAGNITUDE`를 주는 ν 0.495 외팔보를 거부하기 전에 한 번 실행했습니다. Studio 맞춤 페이지의 **엄격** 확인란도 같은 말을 합니다. [매개변수 맞춤](packages/simcase/fit.md#결과).
