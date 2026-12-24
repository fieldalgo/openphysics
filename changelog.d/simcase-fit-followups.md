# Changed

## English

- `simcase`: **`simcase.fit` names a parameter that one curve checks far better than the others, and a strict fit finishes before it refuses.**
  - A parameter is named at a curve when the other curves check it only to a standard error more than 10 times larger: `only curve 'A' determines a well; the other curves check it only to a standard error 24 times larger`. The other curves' standard error comes from the fit restated with that curve on its own copy of the parameter. F measures the check with the shared parameters taken from all curves. Before, any other curve that saw the parameter cleared the flag.
  - `fit(strict=True)` runs to its end as without strict, then raises `E-FIT-STRICT`, naming each unacknowledged code with its path and run count, and carries the finished result as `FitError.result`. The Studio fit page keeps that result and shows the refusal beside it.
  - Point, port, contact and coil names that start with "=", "@", a tab or a carriage return are refused at validation (`E-NAME-FORMULA`), because a spreadsheet reads such a CSV cell as a formula. Names that start with "+" or "-" are kept, and the CSV pages say to import the name column as text.
  - [Parameter fitting](docs/packages/simcase/fit.md#several-curves)

## 한국어

- `simcase`: **`simcase.fit`이 한 곡선이 다른 곡선보다 훨씬 잘 확인하는 매개변수를 밝히고, strict 맞춤은 끝낸 뒤 거부합니다.**
  - 다른 곡선들의 표준오차가 10배보다 크면 그 매개변수를 그 곡선에서 밝힙니다: `only curve 'A' determines a well; the other curves check it only to a standard error 24 times larger`. 다른 곡선들의 표준오차는 그 곡선이 매개변수의 자기 사본을 쓰도록 다시 세운 맞춤에서 구합니다. F는 함께 쓰는 매개변수를 모든 곡선에서 가져왔을 때의 확인을 잽니다. 전에는 매개변수를 보는 다른 곡선이 하나만 있어도 표시가 사라졌습니다.
  - `fit(strict=True)`는 strict가 없을 때처럼 끝까지 실행한 뒤 `E-FIT-STRICT`를 냅니다. 인정되지 않은 코드마다 경로와 실행 수를 적고, 끝난 결과를 `FitError.result`로 지닙니다. Studio 맞춤 페이지는 그 결과를 지니고 곁에 거부를 보여 줍니다.
  - "=", "@", 탭, 캐리지 리턴으로 시작하는 점, 포트, 접점, 코일 이름은 검증에서 거부합니다(`E-NAME-FORMULA`). 스프레드시트가 그런 CSV 칸을 수식으로 읽기 때문입니다. "+"나 "-"로 시작하는 이름은 그대로 두며, CSV 페이지는 이름 열을 텍스트로 가져오라고 말합니다.
  - [매개변수 맞춤](packages/simcase/fit.md#여러-곡선)
