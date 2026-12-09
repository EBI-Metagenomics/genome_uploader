class EnaQueryError(Exception):
    pass


class CredentialsNotSetError(EnaQueryError):
    pass


class InvalidAccessionError(EnaQueryError):
    pass


class EnaEmptyResponseError(EnaQueryError):
    pass


class EnaParseError(EnaQueryError):
    pass


class NoDataException(EnaQueryError):
    pass


class EnaQueueTimeoutError(Exception):
    pass


class SampleRegistrationError(Exception):
    """Some genome samples could not be registered in ENA."""
