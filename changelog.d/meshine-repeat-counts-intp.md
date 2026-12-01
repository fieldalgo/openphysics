# Fixed

## English

- `meshine`: **`refine` and `extrude` work again where the platform index type is 32-bit (the browser runtime, wasm32).** Since the vectorized encroachment test, `refine` passed 64-bit repeat counts to `np.repeat`, which accepts only counts that cast safely to the platform index type; in Pyodide every refinement stopped with "Cannot cast array data from dtype('int64') to dtype('int32') according to the rule 'safe'". `extrude` passed its 64-bit layer counts the same way. Both now pass counts of the platform index type. Meshes on 64-bit platforms are unchanged (the type is the same there). [Development guide](docs/development.md).

## 한국어

- `meshine`: **플랫폼 색인 형식이 32비트인 곳(브라우저 런타임, wasm32)에서 `refine`과 `extrude`가 다시 동작합니다.** 벡터화한 침범 검사 이후 `refine`이 64비트 반복 횟수를 `np.repeat`에 넘겼는데, `np.repeat`은 플랫폼 색인 형식으로 안전하게 바뀌는 횟수만 받습니다. 그래서 Pyodide에서는 모든 세분이 "Cannot cast array data from dtype('int64') to dtype('int32') according to the rule 'safe'"로 멈췄습니다. `extrude`도 64비트 층 개수를 같은 방식으로 넘겼습니다. 이제 둘 다 플랫폼 색인 형식의 횟수를 넘깁니다. 64비트 플랫폼의 격자는 그대로입니다(그곳에서는 같은 형식입니다). [개발 안내](development.md).
