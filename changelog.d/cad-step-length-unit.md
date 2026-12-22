# Fixed

## English

- CAD worker and Studio: **a STEP file's length unit is read or refused, never guessed.** The CAD kernel read a unit it could not make out as millimetres, and an SI prefix it does not know as metres, without a warning: a 30 mm³ part with a misspelt prefix came in as 3 × 10¹⁰ mm³. A unit that is stated and cannot be read (an unknown prefix or name, a conversion factor that is missing or not positive, two different length units) is now refused with `CAD_IMPORT` `units`, `params` `format` `step`, `item` and `message`. A solid without any length unit is still read in millimetres, and the listing says so (`issues` code `unit_missing`). The listing gives each STEP solid's `unit`, as IGES listings do, and reports a solid that hangs outside the file's assembly (`outside_products`), whose placements would otherwise be lost silently.

## 한국어

- CAD 작업기와 Studio: **STEP 파일의 길이 단위는 읽거나 거부하고, 짐작하지 않습니다.** CAD 커널은 알아보지 못한 단위를 밀리미터로, 모르는 SI 접두어를 미터로 경고 없이 읽었습니다. 접두어를 잘못 쓴 30 mm³ 부품이 3 × 10¹⁰ mm³로 들어왔습니다. 적혀 있지만 읽을 수 없는 단위(모르는 접두어나 이름, 빠졌거나 양수가 아닌 환산 계수, 서로 다른 길이 단위 둘)는 이제 `CAD_IMPORT` `units`로 거부하며 `params`는 `format` `step`, `item`, `message`입니다. 길이 단위가 아예 없는 솔리드는 전처럼 밀리미터로 읽고 목록에 알립니다(`issues` 코드 `unit_missing`). 목록은 IGES처럼 STEP 솔리드마다 `unit`을 주고, 파일의 조립체 밖에 있어 배치를 말없이 잃던 솔리드를 알립니다(`outside_products`).
