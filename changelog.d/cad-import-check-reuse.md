# Changed

## English

- Studio CAD worker: **an imported solid is no longer put through SMLib's whole check twice.** The kernel's import already runs that check on each part it reads. When it found nothing to repair in the part, and the worker holds the very body it checked (the part's first instance, not healed), the worker keeps that verdict and runs only the record's own structure and geometry checks. A body that the vertex snap or the repair changed is checked whole again. Replies are byte for byte the same on 47 corpus import documents, with no cache, a cold cache and a warm cache, and `--step-list` replies are the same on all 49 corpus files. The gain is small: 2.0 s over 42 imports, at most 0.16 s on one, because the parts that pass check quickly and those the import flags must be checked again.

## 한국어

- Studio CAD 작업기: **가져온 솔리드를 SMLib 전체 검사에 두 번 넣지 않습니다.** 커널의 가져오기가 읽은 부품마다 이미 그 검사를 돌립니다. 그 검사가 부품에서 고칠 것을 찾지 못했고 작업기가 검사된 바로 그 몸체(부품의 첫 인스턴스, 치유되지 않은 것)를 들고 있으면, 작업기는 그 판정을 그대로 쓰고 레코드 자체의 구조·기하 검사만 돌립니다. 꼭짓점 맞춤이나 수리가 바꾼 몸체는 다시 전부 검사합니다. 말뭉치 가져오기 문서 47개에서 캐시 없음, 빈 캐시, 채워진 캐시 모두 응답이 바이트 단위로 같고, `--step-list` 응답도 말뭉치 파일 49개 모두에서 같습니다. 이득은 작습니다. 가져오기 42번에서 모두 2.0초, 한 번에 많아야 0.16초입니다. 통과하는 부품은 검사가 빠르고, 가져오기가 표시한 부품은 다시 검사해야 하기 때문입니다.
