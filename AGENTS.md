# C++ Coding Guidelines

- **Keep it simple.** Prefer straightforward, readable, and concise code. Avoid overengineering, unnecessary abstractions, design patterns, and additional layers of indirection.
- **Make minimal changes.** Modify only what is necessary to accomplish the requested task. Leave unrelated code untouched.
- **Do not refactor unless explicitly requested.** Do not reorganize code, rename variables, restructure classes, or change existing interfaces without a clear need arising from the task.
- **Avoid unnecessary exception handling.** Do not introduce `try-catch` blocks unless exceptions can be meaningfully handled or recovery is required.
- **Avoid excessive defensive programming.** Do not add redundant validation, null checks, bounds checks, or fallback mechanisms for conditions already guaranteed by the surrounding code. Retain checks necessary for correctness and safety.
- **Avoid premature generalization.** Solve the actual problem rather than hypothetical future use cases.
- **Follow the existing code style.** Preserve naming conventions, formatting, architecture, and programming idioms already used in the project.
- **Avoid unnecessary dependencies.** Do not introduce new libraries, helper classes, or utility functions when a simple implementation is sufficient.
- **Keep comments meaningful.** Explain non-obvious logic and decisions rather than restating what the code does.

Prioritize simplicity, clarity, and correctness over architectural elegance, excessive robustness, or hypothetical extensibility. Do not make unsolicited improvements. If you identify an unrelated issue, mention it separately instead of modifying the code.
