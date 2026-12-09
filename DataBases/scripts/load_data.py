import os
import psycopg
import logging


from queries import DDL_QUERIES, DML_QUERIES
from psycopg.types.json import Jsonb
from decorators import time_decorator, handle_errors
from logging_config import configure_logging
from dotenv import load_dotenv

load_dotenv()
configure_logging()

logger = logging.getLogger(__name__)

DB_NAME = os.getenv("DB_NAME")
DB_USER = os.getenv("DB_USER")
DB_PASSWORD = os.getenv("DB_PASSWORD")
DB_HOST = os.getenv("DB_HOST", "localhost")
DB_PORT = os.getenv("DB_PORT", "5441")

def get_connection():
    return psycopg.connect(
        dbname=DB_NAME,
        user=DB_USER,
        password=DB_PASSWORD,
        host=DB_HOST,
        port=DB_PORT
    )

@time_decorator
@handle_errors
def create_tables() -> None:
    with get_connection() as connection:
        with connection.cursor() as cursor:
            for query in DDL_QUERIES:
                cursor.execute(query)
    logger.info('All tables successfully created or already exists!')

@time_decorator
@handle_errors
def insert_data() -> None:
    with get_connection() as connection:
        with connection.cursor() as cursor:
            for query in DML_QUERIES:
                cursor.execute(query)
    logger.info('Data inserted successfully into SILVER layer!')

def load_to_db(filepath: str) -> None:
    import json

    with open(filepath, "r", encoding='utf-8') as f_o:
        orders_list = json.load(f_o)
        json_data = [(Jsonb(order),) for order in orders_list]
    with get_connection() as connection:
        with connection.cursor() as cursor:
            cursor.execute("""
                CREATE TABLE IF NOT EXISTS raw_orders (
                    id serial PRIMARY KEY,
                    data JSONB NOT NULL
                )
            """)
            cursor.executemany("INSERT INTO raw_orders (data) VALUES (%s)", json_data)
    logger.info('Raw data loaded to raw_orders!')


if __name__ == '__main__':
    create_tables()
    insert_data()