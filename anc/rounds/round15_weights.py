"""Positive integer group multipliers for the four-column certificate."""
from round14_certificate import WITNESSES as ARCHIVED

MULTIPLIERS = {
    (0, 'mean', 0): 149075349,
    (0, 'mean', 1): 149077462,
    (0, 'mean', 2): 149075774,
    (0, 'mean', 3): 149075305,
    (0, 'mean', 4): 149075242,
    (0, 'mean', 5): 149076675,
    (0, 'sym', 0): 149078533,
    (0, 'sym', 1): 149076252,
    (0, 'sym', 2): 149074164,
    (0, 'sym', 3): 149075425,
    (0, 'sym', 4): 149074300,
    (0, 'sym', 5): 149076929,
    (1, 'budget', 0): 149129450,
    (1, 'budget', 1): 149225428,
    (1, 'budget', 3): 149087085,
    (1, 'budget', 4): 150000000,
    (1, 'budget', 5): 149072720,
    (1, 'cap', 3): 149094705,
    (1, 'cap', 5): 144068488,
    (1, 'cap', 6): 149079697,
    (2, 0, 0): 149039206,
    (2, 0, 1): 149030455,
    (2, 0, 2): 149080033,
    (2, 1, 0): 148338951,
    (2, 1, 1): 149291015,
    (2, 2, 0): 149069194,
    (2, 3, 0): 149070965,
    (2, 3, 1): 149028935,
    (2, 3, 2): 149092178,
    (2, 4, 0): 149073599,
}

def multiplier(family, key):
    if family == 2:
        group = key[1] % 3
    else:
        group = key[1] if key[0] == "cap" else int(key[-1]) % 6
    return MULTIPLIERS[family, key[0], group]

WITNESS = tuple([(key, n * multiplier(i, key)) for key, n in rows]
                for i, rows in enumerate(ARCHIVED[0]))
KNOTS = ("129999/200000", "649999/1000000")
WITNESSES = (WITNESS, WITNESS)
