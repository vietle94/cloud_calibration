"""GET requests to the Cloudnet API with retries for temporary server errors."""

import time

import requests


def get(url, params=None, session=None, retries=8, wait_max_s=60, timeout=120):
    """Response of a successful GET. Connection errors, HTTP 429 and 5xx are retried with
    waits of 1, 2, 4, ... s (at most wait_max_s); other HTTP errors are raised at once."""
    s = session or requests
    for attempt in range(retries):
        last = attempt == retries - 1
        try:
            res = s.get(url, params=params, timeout=timeout)
            if last or not (res.status_code == 429 or res.status_code >= 500):
                res.raise_for_status()
                return res
        except requests.HTTPError:
            raise
        except requests.RequestException:
            if last:
                raise
        time.sleep(min(2**attempt, wait_max_s))
