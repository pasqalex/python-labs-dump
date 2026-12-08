DDL_QUERIES = [
    """
    CREATE TABLE IF NOT EXISTS categories (
        category_id INT PRIMARY KEY,
        category_name VARCHAR(100)
    );
    """,

    """
    CREATE TABLE IF NOT EXISTS suppliers (
        supplier_id INT PRIMARY KEY,
        organization VARCHAR(255),
        last_name VARCHAR(100),
        first_name VARCHAR(100),
        position VARCHAR(100),
        work_phone VARCHAR(50),
        mobile_phone VARCHAR(50),
        fax VARCHAR(50),
        address TEXT,
        city VARCHAR(100),
        state VARCHAR(100),
        postal_index VARCHAR(20)
    );
    """,

    """
    CREATE TABLE IF NOT EXISTS clients (
        client_id VARCHAR(50) PRIMARY KEY,
        first_name VARCHAR(100),
        last_name VARCHAR(100),
        address TEXT,
        city VARCHAR(100),
        state VARCHAR(100),
        postal_index VARCHAR(20),
        country VARCHAR(100),
        phone VARCHAR(50),
        credit_card_type INT,
        credit_card_number VARCHAR(50)
    );
    """,

    """
    CREATE TABLE IF NOT EXISTS employees (
        employee_id INT PRIMARY KEY,
        first_name VARCHAR(100),
        last_name VARCHAR(100),
        position VARCHAR(100),
        address TEXT,
        city VARCHAR(100),
        state VARCHAR(100),
        postal_index VARCHAR(20),
        phone VARCHAR(50),
        date_of_birth DATE,
        hire_date DATE,
        notes TEXT
    );
    """,

    """
    CREATE TABLE IF NOT EXISTS products (
        product_id INT PRIMARY KEY,
        product_name VARCHAR(100),
        latin_name VARCHAR(100),
        category_id INT REFERENCES categories(category_id),
        supplier_id INT REFERENCES suppliers(supplier_id),
        quantity_per_package INT,
        price_per_package NUMERIC(10,2),
        quantity_in_stock INT,
        total_goods_value NUMERIC(10,2),
        image TEXT
    );
    """,

    """
    CREATE TABLE IF NOT EXISTS transport_companies (
        transport_company_id INT PRIMARY KEY,
        company_name VARCHAR(100),
        last_name VARCHAR(100),
        first_name VARCHAR(100),
        street VARCHAR(100),
        city VARCHAR(100),
        state VARCHAR(100),
        postal_index VARCHAR(20),
        phone VARCHAR(50)
    );
    """,

    """
    CREATE TABLE IF NOT EXISTS actual_addresses (
        actual_address_id INT PRIMARY KEY,
        client_id VARCHAR(50) REFERENCES clients(client_id),
        region VARCHAR(100),
        city VARCHAR(100),
        street VARCHAR(100),
        house VARCHAR(10),
        building VARCHAR(10),
        postal_index VARCHAR(20),
        phone VARCHAR(50)
    );
    """,

    """
    CREATE TABLE IF NOT EXISTS orders (
        order_id INT PRIMARY KEY,
        client_id VARCHAR(50) REFERENCES clients(client_id),
        employee_id INT REFERENCES employees(employee_id),
        order_date DATE,
        required_completion_date DATE,
        expected_completion_date DATE,
        client_account_number VARCHAR(50)
    );
    """,

    """
    CREATE TABLE IF NOT EXISTS deliveries (
        delivery_id INT PRIMARY KEY,
        transport_company_id INT REFERENCES transport_companies(transport_company_id),
        delivery_date DATE,
        tariff NUMERIC(10,2)
    );
    """,

    """
    CREATE TABLE IF NOT EXISTS order_details (
        order_id INT REFERENCES orders(order_id),
        product_id INT REFERENCES products(product_id),
        quantity INT,
        discount NUMERIC(5,2),
        actual_address_id INT REFERENCES actual_addresses(actual_address_id),
        delivery_id INT REFERENCES deliveries(delivery_id),
        PRIMARY KEY (order_id, product_id)
    );
    """
]

DML_QUERIES = [
    """
    INSERT INTO categories (category_id, category_name)
    SELECT DISTINCT ON ((data->'category_info'->>'category_id')::int)
        (data->'category_info'->>'category_id')::int,
        data->'category_info'->>'category_name'
    FROM raw_orders
    ON CONFLICT (category_id) DO NOTHING;
    """,
    
    """
    INSERT INTO suppliers (supplier_id, organization, last_name, first_name, position, work_phone, mobile_phone, fax, address, city, state, postal_index)
    SELECT DISTINCT ON ((data->'supplier_info'->>'supplier_id')::int)
        (data->'supplier_info'->>'supplier_id')::int,
        data->'supplier_info'->>'organization',
        data->'supplier_info'->>'last_name',
        data->'supplier_info'->>'first_name',
        data->'supplier_info'->>'position',
        data->'supplier_info'->>'work_phone',
        data->'supplier_info'->>'mobile_phone',
        data->'supplier_info'->>'fax',
        data->'supplier_info'->>'address',
        data->'supplier_info'->>'city',
        data->'supplier_info'->>'state',
        data->'supplier_info'->>'postal_index'
    FROM raw_orders
    ON CONFLICT (supplier_id) DO NOTHING;
    """,

    """
    INSERT INTO clients (client_id, first_name, last_name, address, city, state, postal_index, country, phone, credit_card_type, credit_card_number)
    SELECT DISTINCT ON (data->'client'->>'customer_id')
        data->'client'->>'customer_id',
        data->'client'->>'customer_first_name',
        data->'client'->>'customer_last_name',
        data->'client'->>'customer_address',
        data->'client'->>'customer_city',
        data->'client'->>'customer_state',
        data->'client'->>'postal_index',
        data->'client'->>'customer_country',
        data->'client'->>'customer_phone_number',
        (data->'client'->>'credit_card_type')::int,
        data->'client'->>'customer_credit_card_number'
    FROM raw_orders
    ON CONFLICT (client_id) DO NOTHING;
    """,

    """
    INSERT INTO employees (employee_id, first_name, last_name, position, address, city, state, postal_index, phone, date_of_birth, hire_date, notes)
    SELECT DISTINCT ON (data->'employee'->>'employee_id')
        (data->'employee'->>'employee_id')::int,
        data->'employee'->>'first_name',
        data->'employee'->>'last_name',
        data->'employee'->>'position',
        data->'employee'->>'address',
        data->'employee'->>'city',
        data->'employee'->>'state',
        data->'employee'->>'postal_index',
        data->'employee'->>'phone',
        (data->'employee'->>'date_of_birth')::date,
        (data->'employee'->>'hire_date')::date,
        data->'employee'->>'notes'
    FROM raw_orders
    ON CONFLICT (employee_id) DO NOTHING;
    """,

    """
    INSERT INTO products (product_id, product_name, latin_name, category_id, supplier_id, quantity_per_package, price_per_package, quantity_in_stock, total_goods_value, image)
    SELECT DISTINCT ON ((data->'product_info'->>'product_id')::int)
        (data->'product_info'->>'product_id')::int,
        data->'product_info'->>'product_name',
        data->'product_info'->>'latin_name',
        (data->'product_info'->>'category_id')::int,
        (data->'product_info'->>'supplier_id')::int,
        (data->'product_info'->>'quantity_per_package')::int,
        (data->'product_info'->>'price_per_package')::numeric,
        (data->'product_info'->>'quantity_in_stock')::int,
        (data->'product_info'->>'total_goods_value')::numeric,
        data->'product_info'->>'image'
    FROM raw_orders
    ON CONFLICT (product_id) DO NOTHING;
    """,

    """
    INSERT INTO transport_companies (transport_company_id, company_name, last_name, first_name, street, city, state, postal_index, phone)
    SELECT DISTINCT ON ((data->'delivery_info'->>'transport_company_id')::int)
        (data->'delivery_info'->>'transport_company_id')::int,
        data->'delivery_info'->'transport_company'->>'company_name',
        data->'delivery_info'->'transport_company'->>'last_name',
        data->'delivery_info'->'transport_company'->>'first_name',
        data->'delivery_info'->'transport_company'->>'street',
        data->'delivery_info'->'transport_company'->>'city',
        data->'delivery_info'->'transport_company'->>'state',
        data->'delivery_info'->'transport_company'->>'postal_index',
        data->'delivery_info'->'transport_company'->>'phone'
    FROM raw_orders
    ON CONFLICT (transport_company_id) DO NOTHING;
    """,

    """
    INSERT INTO actual_addresses (actual_address_id, client_id, region, city, street, house, building, postal_index, phone)
    SELECT DISTINCT ON ((data->'actual_address'->>'actual_address_id')::int)
        (data->'actual_address'->>'actual_address_id')::int,
        (data->'actual_address'->>'client_id')::varchar,
        data->'actual_address'->>'region',
        data->'actual_address'->>'city',
        data->'actual_address'->>'street',
        data->'actual_address'->>'house',
        data->'actual_address'->>'building',
        data->'actual_address'->>'postal_index',
        data->'actual_address'->>'phone'
    FROM raw_orders
    ON CONFLICT (actual_address_id) DO NOTHING;
    """,

    """
    INSERT INTO orders (order_id, client_id, employee_id, order_date, required_completion_date, expected_completion_date, client_account_number)
    SELECT 
        (data->'order'->>'order_id')::int,
        data->'client'->>'customer_id',
        (data->'employee'->>'employee_id')::int,
        (data->'order'->>'order_date')::date,
        (data->'order'->>'required_completion_date')::date,
        (data->'order'->>'expected_completion_date')::date,
        data->'order'->>'client_account_number'
    FROM raw_orders
    ON CONFLICT (order_id) DO NOTHING;
    """,

    """
    INSERT INTO deliveries (delivery_id, transport_company_id, delivery_date, tariff)
    SELECT 
        (data->'delivery_info'->>'delivery_id')::int,
        (data->'delivery_info'->>'transport_company_id')::int,
        (data->'delivery_info'->>'delivery_date')::date,
        (data->'delivery_info'->>'tariff')::numeric
    FROM raw_orders
    ON CONFLICT (delivery_id) DO NOTHING;
    """,

    """
    INSERT INTO order_details (order_id, product_id, quantity, discount, actual_address_id, delivery_id)
    SELECT 
        (data->'order'->>'order_id')::int,
        (detail->>'product_id')::int,
        (detail->>'quantity')::int,
        (detail->>'discount')::numeric,
        (detail->>'actual_address_id')::int,
        (detail->>'delivery_id')::int
    FROM raw_orders,
    LATERAL jsonb_array_elements(data->'order_details') AS detail
    ON CONFLICT (order_id, product_id) DO NOTHING;
    """
]