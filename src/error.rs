use std::fmt;

/// Every failure ends the run with a message on stderr and a non-zero exit code.
#[derive(Debug)]
pub enum Error {
    /// Problem in the input deck, located at a 1-based line of the deck or an included file.
    Input {
        file: String,
        line: usize,
        card: String,
        message: String,
    },
    /// Bad command line: the message is the usage line.
    Usage(String),
    /// A bad value of an environment variable that configures ccx-rs.
    Environment(String),
    Io(String),
    /// The stiffness matrix is singular (rigid-body modes or unconnected DOFs).
    Singular,
    /// Any other failure of the linear solver.
    SolverFailed(String),
    Model(String),
    /// A nonlinear step stopped in this 1-based step and increment, for the reason given.
    NoConvergence {
        step: usize,
        increment: usize,
        message: String,
    },
}

impl Error {
    pub fn input(file: &str, line: usize, card: &str, message: impl Into<String>) -> Self {
        Error::Input {
            file: file.to_string(),
            line,
            card: card.to_string(),
            message: message.into(),
        }
    }
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Input {
                file,
                line,
                card,
                message,
            } => {
                write!(
                    f,
                    "*ERROR reading input, line {line} of {file}: {message}\n  card: {card}"
                )
            }
            Error::Usage(usage) => write!(f, "{usage}"),
            Error::Environment(message) => write!(f, "*ERROR in environment: {message}"),
            Error::Io(message) => write!(f, "*ERROR: {message}"),
            Error::Singular => write!(
                f,
                "*ERROR in solver: the stiffness matrix is singular: the model has rigid-body \
                 modes (insufficient boundary conditions) or unconnected degrees of freedom"
            ),
            Error::SolverFailed(message) => {
                write!(f, "*ERROR in solver: the linear solver failed: {message}")
            }
            Error::Model(message) => write!(f, "*ERROR in model: {message}"),
            Error::NoConvergence {
                step,
                increment,
                message,
            } => write!(f, "*ERROR in step {step}, increment {increment}: {message}"),
        }
    }
}

pub type Result<T> = std::result::Result<T, Error>;
