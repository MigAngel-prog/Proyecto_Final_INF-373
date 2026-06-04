<?php require_once __DIR__ . '/config.php'; ?>
<!DOCTYPE html>
<html lang="es">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title><?= SITE_TITLE ?></title>
<link href="<?= FONTS_URL ?>" rel="stylesheet">
<script src="<?= CHART_JS_URL ?>"></script>
<link rel="stylesheet" href="<?= CSS_PATH ?>">
</head>
<body>

<?php include __DIR__ . '/../html/nav.html'; ?>
<?php include __DIR__ . '/../html/hero.html'; ?>
<?php include __DIR__ . '/../html/escenario-a.html'; ?>
<?php include __DIR__ . '/../html/escenario-b.html'; ?>
<?php include __DIR__ . '/../html/escenario-c.html'; ?>
<?php include __DIR__ . '/../html/escenario-d.html'; ?>
<?php include __DIR__ . '/../html/escenario-e.html'; ?>
<?php include __DIR__ . '/../html/escenario-f.html'; ?>
<?php include __DIR__ . '/../html/escenario-g.html'; ?>
<?php include __DIR__ . '/../html/conclusiones.html'; ?>
<?php include __DIR__ . '/../html/footer.html'; ?>

<script src="../js/script.js"></script>
</body>
</html>