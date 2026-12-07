import os
import psycopg
import logging
import random
import json


from dotenv import load_dotenv
from decorators import time_decorator, handle_errors
from datetime import timedelta, datetime
from faker import Faker
from psycopg.types.json import Jsonb

from logging_config import configure_logging
# from load_data import load_to_db
configure_logging()
load_dotenv()

fake = Faker('en_US')

logger = logging.getLogger(__name__)

@time_decorator
def generate_order(order_id: int) -> dict:
    order_date = fake.date_this_year()
    required_date = order_date + timedelta(days=random.randint(3, 10))
    expected_date = order_date + timedelta(days=random.randint(1, 3))

    product_id = random.randint(1, 100)
    category_id = random.randint(1, 10)
    supplier_id = random.randint(1, 5)

    order_data = {
        "order": {
            "order_id": order_id,
            "order_date": str(order_date),
            "required_completion_date": str(required_date),
            "expected_completion_date": str(expected_date),
            "client_account_number": f"{fake.random_number(digits=5)}"
        },
        "client": {
            "customer_id": f"{random.randint(1, 100000)}",
            "customer_first_name": fake.first_name(),
            "customer_last_name": fake.last_name(),
            "customer_address": fake.street_address(),
            "customer_city": fake.city(),
            "customer_state": fake.state(),
            "postal_index": fake.postcode(),
            "customer_country": fake.country(),
            "customer_phone_number": fake.phone_number(),
            "credit_card_type": random.randint(0, 3),
            "customer_credit_card_number": fake.credit_card_number()
        },
        "employee": {
            "employee_id": random.randint(1, 100000),
            "first_name": fake.first_name(),
            "last_name": fake.last_name(),
            "position": random.choice(["Manager", "Sales Rep", "Director"]),
            "address": fake.street_address(),
            "city": fake.city(),
            "state": fake.state(),
            "postal_index": fake.postcode(),
            "phone": fake.phone_number(),
            "date_of_birth": str(fake.date_of_birth(minimum_age=20, maximum_age=60)),
            "hire_date": str(fake.date_between(start_date='-10y', end_date='today')),
            "notes": fake.text(max_nb_chars=50)
        },
        "order_details": [
            {
                "product_id": product_id,
                "product_name": fake.word().capitalize() + " Flower",
                "quantity": random.randint(1, 20),
                "discount": round(random.uniform(0, 0.2), 2),
                "actual_address_id": random.randint(1, 100),
                "delivery_id": random.randint(1, 100)
            }
        ],
        "delivery_info": {
            "delivery_id": random.randint(1, 10000),
            "transport_company_id": random.randint(1, 5),
            "delivery_date": str(expected_date),
            "tariff": round(random.uniform(200, 1000), 2),
            "transport_company": {
                "company_name": random.choice(["CDEK", "Boxberry", "Post", "DHL"]),
                "last_name": fake.last_name(),
                "first_name": fake.first_name(),
                "street": fake.street_name(),
                "city": fake.city(),
                "state": fake.state(),
                "postal_index": fake.postcode(),
                "phone": fake.phone_number()
            }
        },
        "actual_address": {
            "actual_address_id": random.randint(1, 100),
            "region": fake.state(),
            "city": fake.city(),
            "street": fake.street_name(),
            "house": str(random.randint(1, 100)),
            "building": random.choice(["A", "B", "1", "2", None]),
            "postal_index": fake.postcode(),
            "phone": fake.phone_number()
        },
        "product_info": {
            "product_id": product_id,
            "product_name": fake.word().capitalize() + " Flower",
            "latin_name": fake.word().capitalize(),
            "category_id": category_id,
            "supplier_id": supplier_id,
            "quantity_per_package": random.randint(10, 50),
            "price_per_package": round(random.uniform(500, 2000), 2),
            "quantity_in_stock": random.randint(0, 500),
            "total_goods_value": round(random.uniform(1000, 100000), 2),
            "image": f"{fake.word()}.jpg"
        }
    }
    return order_data
        
@time_decorator
@handle_errors
def generate_raw_data(orders: int, filename: str):
    all_orders = [generate_order(i) for i in range(1, orders + 1)]
    
    with open(filename, 'w', encoding='utf-8') as  f_o:
        json.dump(all_orders, f_o, ensure_ascii=False, indent=2)

def load_to_db(filepath: str) -> None:

    DB_NAME = os.getenv("DB_NAME")
    DB_USER = os.getenv("DB_USER")
    DB_PASSWORD = os.getenv("DB_PASSWORD")
    DB_HOST = os.getenv("DB_HOST", "db")
    DB_PORT = os.getenv("DB_PORT", "5432")

    
    with open(filepath, "r", encoding='utf-8') as f_o:
        orders_list = json.load(f_o)
        json_data = [(Jsonb(order),) for order in orders_list]
    with psycopg.connect(f'dbname={DB_NAME} user={DB_USER} password={DB_PASSWORD} host={DB_HOST}') as connection:
        with connection.cursor() as cursor:
            cursor.execute("""
                CREATE TABLE IF NOT EXISTS raw_orders (
                    id serial PRIMARY KEY,
                    data JSONB NOT NULL)
            """)
            cursor.executemany("INSERT INTO raw_orders (data) VALUES (%s)", json_data)






if __name__ == '__main__':
    BASE_DIR = os.path.dirname(os.path.abspath(__file__))
    PROJECT_ROOT = os.path.dirname(BASE_DIR)
    raw_dir = os.path.join(PROJECT_ROOT, 'tmp')
    os.makedirs(raw_dir, exist_ok=True)
    file_path = os.path.join(raw_dir, 'raw_orders.json')
    generate_raw_data(1000, file_path)
    load_to_db(file_path)