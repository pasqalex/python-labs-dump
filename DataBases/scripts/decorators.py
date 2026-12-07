import logging
import functools
import time

logger = logging.getLogger(__name__)

def time_decorator(function):
    @functools.wraps(function)
    def wrapper(*args, **kwargs):
        logger.info(f"START [{function.__name__}]:")

        start_time = time.perf_counter()

        try:
            result = function(*args, **kwargs)
        finally:
            logger.info(f'Function [{function.__name__}] finished in {time.perf_counter() - start_time:.4f} seconds')
        return result
    return wrapper


def handle_errors(function):
    @functools.wraps(function)
    def wrapper(*args, **kwargs):
        try:
            return function(*args, **kwargs)
        except Exception as err:
            logger.error(f'Funtion [{function.__name__}] failed with error [{type(err).__name__}]')
            raise
        return wrapper