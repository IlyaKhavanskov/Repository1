import sys

# Handler'ы для разных маршрутов
def home_handler(params):
    return (200, "Home Page")

def admin_handler(params):
    return f"(200 OK , {AdminPanel})"
def user_handler(params):
    # params — это словарь, который мы наполним при парсинге
    return ("(200', f"Hello, {params.get('name', 'Guest)')}!")

def attempt_handler(params):
    return  '(200', f"Good try, {params.get('name', 'Guest')}! Your attempt on task '{params.get('task', 'Unknown')}' is accepted!)"
    

def not_found_handler(params):
    return ('(404', "Not Found)")

# Функция маршрутизации
def router(path):
    if path == "/":
        return home_handler
    elif path.startswith("/user"):
        return user_handler
    elif path.startswith("/attempt"):
        return attempt_handler
    elif path.startswith("/admin"):
        return admin_handler
    return not_found_handler

# WSGI-сервер (генератор) — МИНИМУМ ИЗМЕНЕНИЙ
def wsgi_server():
    """Обрабатывает запросы и возвращает каждый из ответов через yield"""
    
    # 1. Инициализация (prime)
    request_str = yield 
    
    while True:
        # 2. Парсинг (получаем путь из строки "METHOD /path")
        parts = request_str.strip().split()
        print(parts)
        if len(parts) < 2:
            response = not_found_handler({})
        else:
            path = parts[1]
            
            # 3. Маршрутизация
            handler = router(path)
            
            # 4. Имитация извлечения параметров (для примера)
            # В реальном WSGI это делает библиотека, здесь делаем вручную
            params = {}
            if path.startswith("/user/"):
                params['name'] = path.split("/")[-1]
            elif path.startswith("/attempt"):
                
                parts = path.split("/")
                # print(f"части - {parts}")

                if len(parts) >= 0:
                    params['name'] = parts[1].split('name=')[1].split('&')[0]
                    
                    params['task'] = parts[1].split('name=')[1].split('&')[1].split('=')[1]
                    
            # 5. Вызов хендлера
            status, body = handler(params)
            response = f"{status} {body}"
        
        # 6. Отдаем ответ и ждем новый запрос
        request_str = yield response
    
# Имитация работы сервера
app = wsgi_server()
next(app) # Это аналог app.send(None), запускает до первого yield

# Читаем запросы из stdin (как в твоем примере)
for request in sys.stdin:
    print(app.send(request))