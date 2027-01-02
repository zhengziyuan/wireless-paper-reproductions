"""Check the inverse moments and reproduce the means and paired errors from the 50 layouts."""
from pathlib import Path
from worked_example import check_identities, compare


if __name__ == '__main__':
    print(check_identities())
    print(compare(Path(__file__).resolve().parent))
