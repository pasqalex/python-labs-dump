import time
import functools

def timeit_deco(function):
    @functools.wraps(function)
    def wrapper(*args, **kwargs):
        print('Start.')
        start_time = time.perf_counter()

        try:
            result = function(*args, **kwargs)
        finally:
            print(f'Calculations ends in {time.perf_counter() - start_time:.4f} seconds')
        return result
    return wrapper