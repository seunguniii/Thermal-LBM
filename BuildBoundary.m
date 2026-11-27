function boundary = BuildBoundary(row, col, type)
boundary = false(row, col);

switch type
    case "cavity"
        boundary(1, :) = true;
        boundary(end, :) = true;
        boundary(:, 1) = true;
        boundary(:, end) = true;

    case "open tank"
        boundary(:, 1) = true; %left wall
        boundary(:, end) = true; %right wall
        boundary(end, :) = true; %floor

    case "wind tunnel"
    case "periodic"

    otherwise
end
end