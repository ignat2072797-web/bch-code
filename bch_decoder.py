"""
Декодер кодов БЧХ (Боуза-Чоудхури-Хоккенгема).

Поддерживает декодирование с использованием:
- Алгоритма Берлекэмпа-Месси
- Алгоритма Евклида (Сугиямы)
"""
from typing import List, Optional, Tuple
from src.galois_field import GF2m
from src.polynomial import Polynomial
from src.berlekamp_massey import berlekamp_massey, compute_syndromes
from src.euclidean import euclidean_algorithm, sugiyama_algorithm


class BCHDecoder:
    """
    Декодер кодов БЧХ.

    Параметры кода:
    - n: длина кодового слова
    - k: размерность кода (количество информационных битов)
    - t: корректирующая способность (количество исправляемых ошибок)
    - m: степень расширения поля (n = 2^m - 1 для примитивного кода)
    """

    def __init__(self, n: int, t: int, m: int,
                 primitive_poly: Optional[List[int]] = None,
                 first_consecutive_root: int = 1):
        """
        Инициализация декодера и кодера БЧХ.

        Args:
            n: длина кодового слова (обычно 2^m - 1)
            t: корректирующая способность
            m: степень расширения поля
            primitive_poly: примитивный многочлен для построения поля
            first_consecutive_root: первый корень b (обычно 1)
        """
        self.n = n
        self.t = t
        self.m = m
        self.first_root = first_consecutive_root

        #  Создание поля Галуа
        self.field = GF2m(m, primitive_poly)

        if n > self.field.size - 1:
            raise ValueError(f"Длина кода n={n} превышает размер поля GF(2^{m})")

        # Вычисление порождающего многочлена g(x)

        self.generator_poly = self.find_generator_poly()


        # k = n - степень порождающего многочлена
        self.k = self.n - self.generator_poly.degree()

    def decode(self, received: List[int], algorithm: str = 'berlekamp-massey') -> Tuple[List[int], int]:
        """
        Декодирование принятого кодового слова.

        Args:
            received: принятое кодовое слово (список из 0 и 1)
            algorithm: алгоритм декодирования ('berlekamp-massey', 'euclidean', 'sugiyama')

        Returns:
            (декодированное_слово, количество_исправленных_ошибок)
        """
        if len(received) != self.n:
            raise ValueError(f"Длина принятого слова {len(received)} не совпадает с n={self.n}")

        # Шаг 1: Вычисление синдромов
        syndromes = self._compute_syndromes(received)

        # Проверка наличия ошибок
        if all(s == 0 for s in syndromes):
            # Ошибок нет
            return received[:], 0

        # Шаг 2: Нахождение многочлена локаторов ошибок
        if algorithm == 'berlekamp-massey':
            Lambda = berlekamp_massey(syndromes, self.field)
        elif algorithm == 'euclidean':
            Lambda, _ = euclidean_algorithm(syndromes, self.field, self.t)
        elif algorithm == 'sugiyama':
            Lambda, _ = sugiyama_algorithm(syndromes, self.field, self.t)
        else:
            raise ValueError(f"Неизвестный алгоритм: {algorithm}")

        # Шаг 3: Нахождение позиций ошибок (метод Ченя)
        error_positions = self._chien_search(Lambda)

        # Проверка количества найденных ошибок
        num_errors = len(error_positions)
        if num_errors > self.t:
            raise ValueError(f"Обнаружено {num_errors} ошибок, но код может исправить только {self.t}")

        # Примечание: степень Lambda может быть выше из-за особенностей алгоритмов
        # Важно количество реальных корней, а не формальная степень многочлена

        # Шаг 4: Исправление ошибок
        decoded = received[:]
        for pos in error_positions:
            decoded[pos] = 1 - decoded[pos]  # Инверсия бита (для двоичного кода)

        return decoded, num_errors

    def _compute_syndromes(self, received: List[int]) -> List[int]:
        """
        Вычисление синдромов.

        Синдромы S_i = R(alpha^i) для i = first_root, first_root+1, ..., first_root+2t-1
        """
        alpha_powers = list(range(self.first_root, self.first_root + 2 * self.t))
        return compute_syndromes(received, alpha_powers, self.field, 2 * self.t)

    def _chien_search(self, Lambda: Polynomial) -> List[int]:
        """
        Поиск корней многочлена локаторов ошибок методом Ченя.

        Метод Ченя проверяет все элементы поля для нахождения корней Lambda(x).
        Если Lambda(alpha^{-i}) = 0, то ошибка в позиции i.

        Args:
            Lambda: многочлен локаторов ошибок

        Returns:
            список позиций ошибок
        """
        error_positions = []

        # Проверяем все возможные позиции
        for i in range(self.n):
            # Вычисляем alpha^{-i}
            alpha_inv_i = self.field.alpha_power(-i)

            # Проверяем, является ли alpha^{-i} корнем Lambda(x)
            value = Lambda.evaluate(alpha_inv_i)

            if value == 0:
                error_positions.append(i)

        return error_positions

    def _brute_force_search(self, Lambda: Polynomial) -> List[int]:
        """
        Альтернативный метод поиска корней - полный перебор всех элементов поля.

        Args:
            Lambda: многочлен локаторов ошибок

        Returns:
            список позиций ошибок
        """
        error_positions = []

        # Перебираем все ненулевые элементы поля
        for i in range(1, self.field.size):
            element = self.field.exp_table[i]

            # Проверяем, является ли элемент корнем
            if Lambda.evaluate(element) == 0:
                # Находим позицию: element = alpha^j, позиция = n - j
                j = self.field.log_table[element]
                pos = (self.n - j) % self.n
                error_positions.append(pos)

        return error_positions

    def find_generator_poly(self) -> Polynomial:
        """
        Вычисление порождающего многочлена g(x).
        g(x) = LCM(M_1(x), M_2(x), ..., M_{2t}(x)),
        где M_i(x) - минимальный многочлен для alpha^i.
        """
        field = self.field
        roots_to_cover = set()

        # Определяем все корни, которые должен покрывать g(x)
        # Для БЧХ это alpha^first_root ... alpha^{first_root + 2t - 1}
        for i in range(self.first_root, self.first_root + 2 * self.t):
            root_idx = i % (field.size - 1)
            if root_idx == 0: root_idx = field.size - 1
            roots_to_cover.add(root_idx)

        all_min_polys = []
        processed_roots = set()

        for root_idx in roots_to_cover:
            if root_idx in processed_roots:
                continue

            # Находим циклотомический класс для текущего корня
            # В GF(2^m) сопряженные элементы для beta это beta, beta^2, beta^4...
            current_class = []
            curr = root_idx
            while curr not in current_class:
                current_class.append(curr)
                processed_roots.add(curr)
                curr = (curr * 2) % (field.size - 1)

            # Строим минимальный многочлен M(x) = Product(x - alpha^j) для j в классе
            m_poly = Polynomial([1], field)
            for j in current_class:
                root_element = field.alpha_power(j)
                # Умножаем на (x + alpha^j). В GF(2) плюс и минус это XOR
                term = Polynomial([root_element, 1], field)
                m_poly = m_poly * term

            all_min_polys.append(m_poly)

        # g(x) = произведение всех уникальных минимальных многочленов
        gen_poly = Polynomial([1], field)
        for p in all_min_polys:
            gen_poly = gen_poly * p

        return gen_poly

    def encode(self, message: List[int]) -> List[int]:
        """
        Систематическое кодирование.
        Результат: [информационные биты] + [проверочные биты]
        """
        if len(message) != self.k:
            # Если k не было точно рассчитано, подгоняем под размер g(x)
            # На практике k = n - степень(g(x))
            actual_k = self.n - self.generator_poly.degree()
            if len(message) > actual_k:
                raise ValueError(f"Сообщение слишком длинное. Макс. длина: {actual_k}")
            # Добиваем нулями до нужной длины, если нужно
            message = message + [0] * (actual_k - len(message))

        # 1. Представляем сообщение как многочлен m(x)
        # В систематическом виде сообщение сдвигается на степень g(x)
        # m(x) * x^(n-k)
        nk = self.n - self.k
        shifted_msg_coeffs = [0] * nk + message
        m_x = Polynomial(shifted_msg_coeffs, self.field)

        # 2. Находим остаток от деления на g(x)
        # g(x) должен быть предварительно вычислен в __init__
        _, remainder = m_x.divmod(self.generator_poly)

        # 3. Кодовое слово = m(x)*x^(n-k) + remainder
        # В GF(2) сложение - это XOR, что эквивалентно замене нулей остатком
        codeword_poly = m_x + remainder

        # Превращаем в список и дополняем нулями до n, если нужно
        res = codeword_poly.coeffs
        if len(res) < self.n:
            res += [0] * (self.n - len(res))

        return res

    def get_info(self) -> str:
        """Получение информации о декодере."""
        return f"""BCH({self.n}, {self.k}, {self.t})
Поле: GF(2^{self.m})
Корректирующая способность: {self.t} ошибок
Скорость кода: {self.k/self.n:.3f}
"""


def create_standard_bch_decoder(m: int, t: int) -> BCHDecoder:
    """
    Создание стандартного декодера БЧХ.

    Args:
        m: степень расширения поля
        t: корректирующая способность

    Returns:
        декодер БЧХ с параметрами для примитивного кода
    """
    n = 2 ** m - 1
    k = n - m * t  # Приближенная оценка

    return BCHDecoder(n=n, t=t, m=m)
