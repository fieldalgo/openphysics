# Changed

## English

- CAD meshing: **a model sampled again to lift a refused face (a band laid again, a sphere face seeded again) cuts its bodies at their contact outlines once, not once per sampling, and samples again only while the request has the time.** A further sampling starts only while 1.1 times the longest one so far is left of the request's limit; otherwise the request is refused for time (`CAD_WORKER` `timeout`, `during` `sampling`), as the line on the same mesh under load says. Every answer the worker gives in time is the same, to the byte. With `OPENPHYSICS_CAD_TIMING` set, the worker prints to stderr how long the cutting and each sampling took and what each gave.

## 한국어

- CAD 메시: **거부된 면을 풀려고 모델을 다시 나눌 때(띠를 다시 놓기, 구 면을 다시 씨앗 놓기) 몸체를 접촉 윤곽에서 자르는 일을 나눌 때마다가 아니라 한 번만 하고, 요청에 시간이 있을 때만 다시 나눕니다.** 다음 나눔은 요청 한도에서 지금까지 가장 오래 걸린 나눔의 1.1배가 남아 있을 때만 시작합니다. 아니면 부하에서도 같은 메시에 대한 줄이 말하듯 요청을 시간 때문에 거부합니다(`CAD_WORKER` `timeout`, `during` `sampling`). 시간 안에 주는 답은 모두 바이트까지 같습니다. `OPENPHYSICS_CAD_TIMING`을 두면 작업기가 자르기와 나눔마다 걸린 시간과 그 결과를 stderr에 적습니다.
