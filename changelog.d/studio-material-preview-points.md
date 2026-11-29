# Fixed

## English

- Studio: `/api/materials/preview` samples 2 to 10,000 wavelengths and refuses any other `point_count` with a 422 that says so. The count had no bound: -1 gave a server error and 5,000,000 a 226 MB reply. No Studio page calls the route; its default of 100 is unchanged. [Studio routes](docs/packages/simcase/overview.md).

## 한국어

- Studio: `/api/materials/preview`는 파장 2–10,000개를 샘플링하고, 그 밖의 `point_count`는 그 사실을 알리는 422로 거부합니다. 이전에는 개수에 한계가 없어 -1은 서버 오류를, 5,000,000은 226 MB 응답을 주었습니다. 이 경로를 부르는 Studio 페이지는 없으며 기본값 100은 그대로입니다. [Studio 경로](packages/simcase/overview.md).
