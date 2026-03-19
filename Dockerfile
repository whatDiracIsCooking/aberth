FROM gcc:14

WORKDIR /app

COPY . .

RUN sed -i 's/-std=c++17/-std=c++23/' Makefile && make

CMD ["./build/bin/aberth"]
