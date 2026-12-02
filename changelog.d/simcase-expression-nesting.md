# Fixed

## English

- `simcase`: **A deep geometry expression is refused instead of raising, and a chain of parameters reads at any length.** An expression of about 250 nested parentheses, six parameters each 64 parentheses deep, or 150 parameters each naming the next (written last first) raised a bare `RecursionError`, and Studio answered 500; how deep was too deep depended on the caller and on the order of the keys. One expression now holds at most 64 levels of parentheses and prefix signs open at once, and more is `E-DOMAIN` at its path ("the expression nests more than 64 levels of parentheses and signs"). A parameter that another one names is read by a loop, so a chain of 5,000 parameters reads in either key order to the same values. An expression of 65 to about 240 levels that read before is refused.

## 한국어

- `simcase`: **깊은 지오메트리 식은 예외 대신 거부되고, 파라미터 사슬은 길이에 상관없이 읽힙니다.** 괄호가 250겹쯤 중첩된 식, 각각 64겹인 파라미터 여섯 개, 다음 것을 가리키는 파라미터 150개(뒤에서부터 적은 경우)는 `RecursionError`가 그대로 나왔고 Studio는 500으로 답했습니다. 어디서부터 너무 깊은지는 호출한 쪽과 키의 순서에 따라 달랐습니다. 이제 식 하나는 괄호와 앞에 붙는 부호를 합쳐 한 번에 최대 64단계까지 열어 둘 수 있고, 그보다 깊으면 그 경로에서 `E-DOMAIN`입니다("the expression nests more than 64 levels of parentheses and signs"). 다른 파라미터가 가리키는 파라미터는 반복문으로 읽으므로, 5,000개의 사슬도 키 순서와 무관하게 같은 값으로 읽힙니다. 전에는 읽히던 65~약 240단계의 식은 거부됩니다.
