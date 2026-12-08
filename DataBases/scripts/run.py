import os
import logging
import sys

from generator import generate_order, generate_raw_data
from load_data import get_connection, create_tables, insert_data, load_to_db
from logging_config import configure_logging


configure_logging()

logger = logging.getLogger(__name__)

if __name__ == '__main__':
    BASE_DIR = os.path.dirname(os.path.abspath(__file__))
    PROJECT_ROOT = os.path.dirname(BASE_DIR)
    raw_dir = os.path.join(PROJECT_ROOT, 'tmp')
    os.makedirs(raw_dir, exist_ok=True)

    file_path = os.path.join(raw_dir, 'raw_orders.json')

    try:
        logger.info('Start pipeline.')
        logger.info('GENERATE raw data:')
        generate_raw_data(1000, file_path)

        logger.info('LOADING raw JSON into database. BRONZE layer.')
        load_to_db(file_path)

        logger.info('CREATING SILVER layer structure.')
        create_tables()

        logger.info('INSERTING raw JSON data into tables. SILVER layer.')
        insert_data()

        logger.info('Pipeline done SUCCESSFULLY!')
    except Exception as e:
        logger.critical(f'Pipeline failed with error: {e}', exc_info=True)
        sys.exit(1)